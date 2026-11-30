#' Prepare Inputs for Variational Logistic FoSR
#'
#' Constructs time and covariate bases and ridge-based initial coefficients
#' for \code{fosr()}.
#'
#' @inheritParams fosr
#' @param rows Subject row locations returned by \code{data_clean()}.
#' @return A list containing \code{B_full}, subject covariate designs,
#' spline knots and boundary knots, initial variational parameters
#' (\code{zeta}), initial coefficients (\code{alpha_init}), and
#' information about the initialization subsample.
bfpca_cov_argPreparation <- function(
    data,
    M_spline,
    formula,
    rows,
    max_init_rows = 1e6,
    covariate_model = c("linear", "additive", "mixed"),
    M_spline_x = 5,
    additive_cols = NULL,
    linear_cols = NULL,
    lambda_init = 1e-4
) {
  covariate_model <- match.arg(covariate_model)
  fml <- if (inherits(formula, "formula")) {
    formula
  } else {
    stats::as.formula(formula)
  }
  terms_obj <- stats::terms(fml)
  response_var <- all.vars(fml)[1]
  N <- nrow(data)
  I <- nrow(rows)
  B_full_obj <- splines::bs(
    data$index, df = M_spline, degree = 3, intercept = TRUE
  )
  B_full <- unclass(B_full_obj)
  storage.mode(B_full) <- "double"
  subject_df <- data[rows$first_row, , drop = FALSE]
  rhs_vars <- all.vars(stats::delete.response(terms_obj))
  term_labels <- attr(terms_obj, "term.labels")
  if (length(term_labels) != length(rhs_vars) ||
      !setequal(term_labels, rhs_vars)) {
    stop("Use a simple formula, such as value ~ age + income + BMI.")
  }
  features <- prepare_subject_features(
    subject_df, rhs_vars, covariate_model,
    M_spline_x, additive_cols, linear_cols
  )
  S <- features$S
  p_fixed <- ncol(S) - 1

  # Use a subset of subjects for large-data initialization.
  subject_n <- rows$last_row - rows$first_row + 1
  if (N <= max_init_rows) {
    init_subject_idx <- seq_len(I)
  } else {
    n_keep <- max(1, min(I, floor(max_init_rows / mean(subject_n))))
    init_subject_idx <- unique(
      as.integer(round(seq(1, I, length.out = n_keep)))
    )
  }
  init_lengths <- subject_n[init_subject_idx]
  init_rows <- unlist(
    Map(
      seq.int,
      rows$first_row[init_subject_idx],
      rows$last_row[init_subject_idx]
    ),
    use.names = FALSE
  )
  B_init_sp <- Matrix::Matrix(
    B_full[init_rows, , drop = FALSE], sparse = TRUE
  )
  if (p_fixed > 0) {
    subject_rep <- rep(init_subject_idx, times = init_lengths)
    F_init <- features$fixed_features[subject_rep, , drop = FALSE]
    fixed_blocks <- lapply(seq_len(p_fixed), function(j) {
      Matrix::Diagonal(x = as.numeric(F_init[, j])) %*% B_init_sp
    })
    design_init <- do.call(cbind, c(list(B_init_sp), fixed_blocks))
  } else {
    design_init <- B_init_sp
  }
  fit <- glmnet::glmnet(
    x = Matrix::drop0(design_init),
    y = data[[response_var]][init_rows],
    family = "binomial",
    alpha = 0,
    lambda = lambda_init,
    standardize = FALSE,
    intercept = FALSE,
    thresh = 1e-6,
    maxit = 200
  )
  coefs_ridge <- drop(
    as.matrix(stats::coef(fit, s = lambda_init))[-1, , drop = FALSE]
  )
  R <- ncol(S)
  alpha_mat_init <- matrix(
    coefs_ridge, nrow = M_spline, ncol = R
  )
  colnames(alpha_mat_init) <- colnames(S)
  fixed_init <- if (p_fixed > 0) {
    split(
      coefs_ridge[-seq_len(M_spline)],
      rep(seq_len(p_fixed), each = M_spline)
    )
  } else {
    list()
  }

  list(
    B_full = B_full,
    S = S,
    X = features$X,
    fixed_features = features$fixed_features,
    fixed_feature_names = features$fixed_feature_names,
    covariate_names = features$covariate_names,
    covariate_model = covariate_model,
    additive_cols = features$additive_cols,
    linear_cols = features$linear_cols,
    surface_info = features$surface_info,
    surface_infos = features$surface_infos,
    M_spline_x_by_additive = features$M_spline_x_by_additive,
    knots = attr(B_full_obj, "knots"),
    Boundary.knots = attr(B_full_obj, "Boundary.knots"),
    zeta = rnorm(N) * 0.5,
    alpha_init = list(
      baseline = coefs_ridge[seq_len(M_spline)],
      covariates = fixed_init,
      alpha_mat = alpha_mat_init
    ),
    init_n_subjects = length(init_subject_idx),
    init_n_rows = length(init_rows)
  )
}

#' Optimize the Variational Logistic FoSR Model
#'
#' Runs the variational EM updates for fixed and random functional effects.
#'
#' @inheritParams fosr
#' @param df Long-format input data.
#' @param B_full Observation-level time B-spline design matrix.
#' @param S Subject-level fixed-effect design matrix (I x R; row i is s_i^T).
#' @param zeta_init Initial observation-level variational parameters.
#' @param alpha_init Initial spline coefficients from
#'   \code{bfpca_cov_argPreparation()}.
#' @param rows Subject row locations returned by \code{data_clean()}.
#' @param Y_vec Optional response vector; defaults to \code{df$value}.
#' @return A list with \code{alpha_mat} (fixed-effect coefficients),
#'   \code{psi_coefs} (functional random-effect coefficients),
#'   \code{scores} (subject scores), and \code{error} (EM convergence values).
bfpca_cov_optimize <- function(
    df,
    B_full,
    S,
    M_spline,
    zeta_init,
    alpha_init,
    rows,
    npc = 1,
    maxiter = 50,
    error_thresh = 1e-3,
    print.iter = FALSE,
    Y_vec = NULL,
    cores = 1L
) {
  if (!is.numeric(cores) || length(cores) != 1L ||
      !is.finite(cores) || cores < 1L || cores != as.integer(cores)) {
    stop("cores must be a positive integer.")
  }
  cores <- as.integer(cores)
  I <- nrow(rows)
  first0 <- as.integer(rows$first_row - 1)
  last0 <- as.integer(rows$last_row - 1)
  if (is.null(Y_vec)) Y_vec <- df$value
  Y_vec <- as.numeric(Y_vec)
  zeta <- pmax(as.numeric(zeta_init), 1e-3)
  R <- ncol(S)
  M <- M_spline
  alpha_mat <- alpha_init$alpha_mat
  set.seed(2025)
  psi_coefs <- matrix(
    rnorm(M * npc, sd = 0.1), nrow = M, ncol = npc
  )
  scores <- matrix(0, nrow = I, ncol = npc)
  error_vec <- rep(NA_real_, maxiter)
  prev_alpha <- as.numeric(alpha_mat)
  prev_psi <- psi_coefs
  iter_done <- maxiter

  # Constant within one FoSR fit.
  r_mat <- compute_r_mat_cpp(
    B_full, Y_vec, first0, last0, cores = cores
  )

  for (iter in seq_len(maxiter)) {
    if (print.iter) cat("FoSR iter", iter, "...\n")

    em_out <- em_iteration_structured_cpp(
      B_full = B_full,
      Y = Y_vec,
      zeta_in = zeta,
      S = S,
      alpha_mat = alpha_mat,
      psi_coefs = psi_coefs,
      r_mat = r_mat,
      first0 = first0,
      last0 = last0,
      cores = cores
    )

    scores <- as.matrix(em_out$scores)
    zeta <- pmax(as.numeric(em_out$zeta), 1e-3)

    coef_mat <- matrix(
      as.numeric(em_out$phi_vec),
      nrow = M,
      ncol = R + npc
    )

    alpha_mat <- coef_mat[, seq_len(R), drop = FALSE]
    colnames(alpha_mat) <- colnames(S)
    psi_coefs <- coef_mat[, R + seq_len(npc), drop = FALSE]

    alpha_coefs <- as.numeric(alpha_mat)

    if (iter > 1) {
      da <- sum((alpha_coefs - prev_alpha)^2, na.rm = TRUE)
      db <- sum((psi_coefs - prev_psi)^2, na.rm = TRUE)
      error_vec[iter] <- da + db

      if (print.iter) cat("  error =", error_vec[iter], "\n")

      if (error_vec[iter] < error_thresh) {
        iter_done <- iter
        break
      }
    } else {
      error_vec[iter] <- Inf
    }

    prev_alpha <- alpha_coefs
    prev_psi <- psi_coefs
  }

  list(
    alpha_mat = alpha_mat,
    psi_coefs = psi_coefs,
    scores = scores,
    error = error_vec[seq_len(iter_done)]
  )
}

#' Variational Logistic Function-on-Scalar Regression
#'
#' Estimates time-varying covariate effects and subject-specific functional
#' random effects for binomial curves by variational EM. Covariate effects
#' can be linear, additive, or mixed.
#'
#' @param data Long-format data frame containing \code{id}, \code{index},
#' \code{value}, and covariates appearing in \code{formula}.
#' @param formula Formula for main-effect scalar covariates, such as
#' \code{value ~ age + BMI}. Interactions are not supported.
#' @param M_spline Number of cubic B-spline basis functions for time.
#' @param npc Number of functional principal components.
#' @param maxiter Maximum number of variational EM iterations.
#' @param error_thresh Convergence tolerance for variational EM.
#' @param print.iter Logical; print EM iteration information.
#' @param seed Random seed for initialization.
#' @param row_obj Optional subject row locations returned by
#' \code{data_clean()}.
#' @param max_init_rows Maximum number of observations used for ridge
#' initialization.
#' @param covariate_model One of \code{"linear"}, \code{"additive"}, or
#' \code{"mixed"}.
#' @param M_spline_x Number of B-spline basis functions for additive
#' covariate effects; a scalar or one value per additive covariate.
#' @param additive_cols Names of covariates modeled with additive effects.
#' @param linear_cols Names of covariates modeled with linear effects.
#' @param lambda_init Ridge penalty used to initialize the fixed effects.
#' @param cores Number of C++ threads when OpenMP is supported; otherwise
#' the kernels run serially.
#' @return An object of class \code{fpca} containing:
#'   \item{fpca_type}{Variational EM fit identifier.}
#'   \item{t_vec, knots, Boundary.knots}{Time grid and spline information.}
#'   \item{alpha, a0_coefs, aJ_coefs}{Population mean and fixed-effect
#'   spline coefficients.}
#'   \item{efunctions, evalues, npc, scores}{Estimated principal
#'   components and subject scores.}
#'   \item{subject_coefs}{Subject-specific time-spline coefficients used
#'   for registration and prediction.}
#'   \item{Yhat, Y, family, error}{Fitted linear predictors, input data,
#'   family, and EM convergence history.}
#'   \item{surface_infos, surface_coefs_list, linear_coefs, linear_means}{
#'   Information used to evaluate additive and linear covariate effects.}
#'   Other elements retain the covariate specification and initialization
#'   information.
#' @author Linlin Wu \email{linlin.wu@@emory.edu},
#'   Jeff Goldsmith \email{ajg2202@@cumc.columbia.edu},
#'   Julia Wrobel \email{julia.wrobel@@emory.edu}
#' @export
fosr <- function(
    data,
    formula,
    M_spline,
    npc = 1,
    maxiter = 50,
    error_thresh = 1e-4,
    print.iter = FALSE,
    seed = 1988,
    row_obj = NULL,
    max_init_rows = 1e6,
    covariate_model = c("linear", "additive", "mixed"),
    M_spline_x = 5,
    additive_cols = NULL,
    linear_cols = NULL,
    lambda_init = 1e-4,
    cores = 1L
) {
  set.seed(seed)
  covariate_model <- match.arg(covariate_model)
  fml <- if (inherits(formula, "formula")) {
    formula
  } else {
    stats::as.formula(formula)
  }

  resp_name <- all.vars(fml)[1]
  df <- as.data.frame(data)

  # Use value as the response column name.
  if (!("value" %in% names(df)) && !(resp_name %in% names(df))) {
    stop("Response variable not found in data.")
  }
  if (!("value" %in% names(df))) {
    names(df)[match(resp_name, names(df))] <- "value"
  }
  fml[[2]] <- as.name("value")

  if (is.null(row_obj)) {
    dat <- registr::data_clean(df)
    df <- dat$Y
    rows <- dat$Y_rows
  } else {
    rows <- as.data.frame(row_obj)
  }

  first0 <- as.integer(rows$first_row - 1)
  last0 <- as.integer(rows$last_row - 1)

  prep <- bfpca_cov_argPreparation(
    data = df,
    M_spline = M_spline,
    formula = fml,
    rows = rows,
    max_init_rows = max_init_rows,
    covariate_model = covariate_model,
    M_spline_x = M_spline_x,
    additive_cols = additive_cols,
    linear_cols = linear_cols,
    lambda_init = lambda_init
  )

  opt <- bfpca_cov_optimize(
    df = df,
    B_full = prep$B_full,
    S = prep$S,
    M_spline = M_spline,
    zeta_init = prep$zeta,
    alpha_init = prep$alpha_init,
    rows = rows,
    npc = npc,
    maxiter = maxiter,
    error_thresh = error_thresh,
    print.iter = print.iter,
    Y_vec = df$value,
    cores = cores
  )

  alpha_mat <- opt$alpha_mat
  psi_coefs <- opt$psi_coefs
  scores_unorth <- opt$scores

  M <- M_spline
  t_vec <- seq(min(df$index), max(df$index), length.out = 100)

  Theta_phi_mean <- splines::bs(
    t_vec,
    knots = prep$knots,
    degree = 3,
    intercept = TRUE,
    Boundary.knots = prep$Boundary.knots
  )

  a0 <- alpha_mat[, 1]
  aJ <- alpha_mat[, -1, drop = FALSE]
  colnames(aJ) <- prep$fixed_feature_names

  sbar <- matrix(colMeans(prep$S), ncol = 1)
  rownames(sbar) <- colnames(prep$S)
  alpha_coefs_pop <- as.numeric(alpha_mat %*% sbar)

  # Fixed and random contributions to subject-specific templates.
  subject_coefs <- alpha_mat %*% t(prep$S) +
    psi_coefs %*% t(scores_unorth)
  colnames(subject_coefs) <- as.character(rows$id)

  fits <- fitted_values_by_subject_cpp(
    B_full = prep$B_full,
    subject_coefs = subject_coefs,
    first0 = first0,
    last0 = last0,
    cores = cores
  )

  fittedVals <- data.frame(
    id = df$id,
    index = df$index,
    value = as.numeric(fits)
  )

  # Orthogonalize random-effect functions.
  psi_svd <- svd(Theta_phi_mean %*% psi_coefs)
  efunctions <- psi_svd$u
  evalues <- psi_svd$d^2

  d_diag <- if (length(psi_svd$d) == 1) {
    matrix(psi_svd$d, 1, 1)
  } else {
    diag(psi_svd$d)
  }

  scores_orth <- scores_unorth %*% psi_svd$v %*% d_diag

  xbar <- if (ncol(prep$X) > 0) {
    xb <- colMeans(prep$X)
    matrix(xb, ncol = 1, dimnames = list(names(xb), NULL))
  } else {
    matrix(0, nrow = 0, ncol = 1)
  }

  surface_coefs_list <- lapply(
    prep$surface_infos,
    function(info) {
      aJ[, info$additive_feature_names, drop = FALSE]
    }
  )

  surface_coefs <- if (length(surface_coefs_list) == 1) {
    surface_coefs_list[[1]]
  } else if (length(surface_coefs_list)) {
    surface_coefs_list
  } else {
    NULL
  }

  linear_coefs <- if (length(prep$linear_cols)) {
    aJ[, prep$linear_cols, drop = FALSE]
  } else {
    NULL
  }

  linear_means <- if (length(prep$linear_cols)) {
    colMeans(prep$X[, prep$linear_cols, drop = FALSE])
  } else {
    numeric(0)
  }

  M_spline_x_out <- prep$M_spline_x_by_additive
  if (!length(M_spline_x_out)) {
    M_spline_x_out <- NULL
  } else if (length(M_spline_x_out) == 1) {
    M_spline_x_out <- unname(M_spline_x_out[[1]])
  }

  ret <- list(
    fpca_type = "variationalEM",
    t_vec = t_vec,
    knots = prep$knots,
    Boundary.knots = prep$Boundary.knots,
    alpha = as.numeric(Theta_phi_mean %*% alpha_coefs_pop),
    efunctions = efunctions,
    evalues = evalues,
    npc = npc,
    scores = scores_orth,
    subject_coefs = subject_coefs,
    Yhat = fittedVals,
    Y = df,
    family = "binomial",
    error = opt$error,
    covariate_model = prep$covariate_model,
    additive_cols = prep$additive_cols,
    linear_cols = prep$linear_cols,
    M_spline_x = M_spline_x_out,
    M_spline_x_by_additive = prep$M_spline_x_by_additive,
    a0_coefs = a0,
    aJ_coefs = aJ,
    surface_coefs = surface_coefs,
    surface_info = prep$surface_info,
    surface_coefs_list = surface_coefs_list,
    surface_infos = prep$surface_infos,
    linear_coefs = linear_coefs,
    linear_means = linear_means,

    covariate_names = prep$covariate_names,
    fixed_feature_names = prep$fixed_feature_names,

    alpha_mat = alpha_mat,
    Xbar = xbar,
    Sbar = sbar,
    Qbar = sbar,
    init_n_subjects = prep$init_n_subjects,
    init_n_rows = prep$init_n_rows
  )

  class(ret) <- "fpca"
  ret
}

