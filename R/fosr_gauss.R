#' Prepare Covariate-Adjusted Gaussian FoSR Inputs
#'
#' Constructs the same time basis and centered linear/additive/mixed covariate
#' design as `fosr()`, with Gaussian ridge initialization (`glmnet`).
#'
#' @inheritParams fosr
#' @param rows Subject row locations returned by `data_clean()`.
#' @return Precomputed spline design, fixed-effect features, and initialization.
fosr_gauss_argPreparation <- function(
    data, M_spline, formula, rows, max_init_rows = 1e6,
    covariate_model = c("linear", "additive", "mixed"),
    M_spline_x = 5, additive_cols = NULL, linear_cols = NULL,
    lambda_init = 1e-4
) {
  covariate_model <- match.arg(covariate_model)
  fml <- if (inherits(formula, "formula")) formula else stats::as.formula(formula)
  terms_obj <- stats::terms(fml)
  response_var <- all.vars(fml)[1]
  N <- nrow(data)
  I <- nrow(rows)
  if (M_spline < 4L) stop("M_spline must be at least 4 for cubic B-splines.")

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
    subject_df = subject_df, covariate_names = rhs_vars,
    covariate_model = covariate_model, M_spline_x = M_spline_x,
    additive_cols = additive_cols, linear_cols = linear_cols
  )
  S <- features$S
  p_fixed <- ncol(S) - 1L

  # Preserve the original FoSR initialization policy: if needed, include
  # a deterministic subset of whole subjects, not arbitrary data rows.
  subject_n <- rows$last_row - rows$first_row + 1L
  if (N <= max_init_rows) {
    init_subject_idx <- seq_len(I)
  } else {
    n_keep <- max(1L, min(I, floor(max_init_rows / mean(subject_n))))
    init_subject_idx <- unique(as.integer(round(seq(1, I, length.out = n_keep))))
  }
  init_rows <- unlist(Map(
    seq.int,
    rows$first_row[init_subject_idx],
    rows$last_row[init_subject_idx]
  ), use.names = FALSE)
  init_lengths <- subject_n[init_subject_idx]
  B_init_sp <- Matrix::Matrix(B_full[init_rows, , drop = FALSE], sparse = TRUE)

  if (p_fixed > 0L) {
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
    y = as.numeric(data[[response_var]][init_rows]),
    family = "gaussian", alpha = 0, lambda = lambda_init,
    standardize = FALSE, intercept = FALSE,
    thresh = 1e-6, maxit = 200
  )
  coefs_ridge <- drop(as.matrix(stats::coef(fit, s = lambda_init))[-1, , drop = FALSE])
  R <- ncol(S)
  alpha_mat_init <- matrix(coefs_ridge, nrow = M_spline, ncol = R)
  colnames(alpha_mat_init) <- colnames(S)
  fixed_init <- if (p_fixed > 0L) {
    split(coefs_ridge[-seq_len(M_spline)], rep(seq_len(p_fixed), each = M_spline))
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
    alpha_init = list(
      baseline = coefs_ridge[seq_len(M_spline)],
      covariates = fixed_init,
      alpha_mat = alpha_mat_init
    ),
    init_n_subjects = length(init_subject_idx),
    init_n_rows = length(init_rows)
  )
}

#' Optimize Gaussian Function-on-Scalar Regression by EM
#'
#' Fits Y_i = B_i A s_i + B_i Psi c_i + eps_i with c_i ~ N(0,I)
#' and eps_i ~ N(0,sigma2 I). Unlike logistic VL-FoSR, the Gaussian
#' conditional score posterior is available in closed form.
#'
#' @param B_full Observation-level time spline design.
#' @param S Subject-level fixed-effect design matrix (I x R).
#' @param M_spline Number of time spline basis functions.
#' @param alpha_init Gaussian ridge initialization from argPreparation.
#' @param rows Subject row locations.
#' @param Y_vec Numeric Gaussian response vector.
#' @param npc Number of random-effect components.
#' @param maxiter Maximum EM iterations.
#' @param error_thresh EM convergence tolerance.
#' @param print.iter Print convergence information.
#' @param seed Seed for random component initialization.
#' @param sigma2_min Numerical lower bound on residual variance.
#' @param ridge_em Small diagonal stabilizer for the M-step normal equations.
#' @param cores Reserved for compatibility with `fosr()` (R implementation is serial).
#' @return Fixed-effect spline coefficients, random-effect spline coefficients,
#'   posterior scores, residual variance, and convergence history.
fosr_gauss_optimization <- function(
    B_full, S, M_spline, alpha_init, rows, Y_vec,
    npc = 1, maxiter = 50, error_thresh = 1e-4,
    print.iter = FALSE, seed = 1988,
    sigma2_min = 1e-8, ridge_em = 1e-8, cores = 1L
) {
  if (length(cores) != 1L || !is.finite(cores) || cores < 1L ||
      cores != as.integer(cores)) {
    stop("cores must be a positive integer.")
  }
  if (as.integer(cores) > 1L) {
    warning("fosr_gauss_optimization() currently runs serially; cores is ignored.")
  }
  if (npc < 1L || npc != as.integer(npc) || maxiter < 1L) {
    stop("npc and maxiter must be positive integers.")
  }

  I <- nrow(rows)
  M <- M_spline
  R <- ncol(S)
  n_coef_blocks <- R + npc
  N <- length(Y_vec)
  alpha_mat <- alpha_init$alpha_mat
  stopifnot(nrow(B_full) == N, ncol(B_full) == M,
            nrow(S) == I, all(dim(alpha_mat) == c(M, R)))

  # Cache the subject crossproducts Theta_i^T Theta_i, Theta_i^T Y_i,
  # and Y_i^T Y_i. The time basis is fixed within each FoSR fit.
  B_crossprod <- array(0, dim = c(M, M, I))
  B_Y <- matrix(0, nrow = M, ncol = I)
  Y_sq <- numeric(I)
  for (i in seq_len(I)) {
    idx <- rows$first_row[i]:rows$last_row[i]
    B_i <- B_full[idx, , drop = FALSE]
    yi <- Y_vec[idx]
    B_crossprod[, , i] <- crossprod(B_i)
    B_Y[, i] <- crossprod(B_i, yi)
    Y_sq[i] <- sum(yi * yi)
  }

  # Initialize sigma2 from the fixed-effect ridge fit.
  sigma2 <- 0
  for (i in seq_len(I)) {
    mean_coef_i <- as.vector(alpha_mat %*% S[i, ])
    G_i <- B_crossprod[, , i]
    sigma2 <- sigma2 + max(
      0, Y_sq[i] - 2 * sum(B_Y[, i] * mean_coef_i) +
        sum(mean_coef_i * (G_i %*% mean_coef_i))
    )
  }
  sigma2 <- max(sigma2 / N, sigma2_min)
  set.seed(seed)
  psi_coefs <- matrix(rnorm(M * npc, sd = max(0.05, 0.25 * sqrt(sigma2))),
                      nrow = M, ncol = npc)
  error <- numeric(maxiter)
  scores <- matrix(0, nrow = I, ncol = npc)

  for (iter in seq_len(maxiter)) {
    temp_alpha_coefs <- alpha_mat
    temp_psi_coefs <- psi_coefs
    temp_sigma2 <- sigma2
    # Under the column-major vectorization of [alpha | psi], the normal
    # equation block for subject i is E[u_i u_i^T] (x) Theta_i^T Theta_i.
    phi_a_sum <- matrix(0, M * n_coef_blocks, M * n_coef_blocks)
    phi_b_sum <- numeric(M * n_coef_blocks)
    score_cov <- array(0, dim = c(npc, npc, I))

    for (i in seq_len(I)) {
      G_i <- B_crossprod[, , i]
      s_i <- as.numeric(S[i, ])
      fixed_i <- as.vector(alpha_mat %*% s_i)
      psi_quad_i <- crossprod(psi_coefs, G_i %*% psi_coefs)
      Ci <- solve(diag(npc) + psi_quad_i / sigma2)
      mi <- as.vector(Ci %*% crossprod(
        psi_coefs, B_Y[, i] - G_i %*% fixed_i
      ) / sigma2)
      scores[i, ] <- mi
      score_cov[, , i] <- Ci

      u_bar_i <- c(s_i, mi)
      u_second_i <- tcrossprod(u_bar_i)
      random_cols <- (R + 1L):n_coef_blocks
      u_second_i[random_cols, random_cols] <- u_second_i[random_cols, random_cols] + Ci
      phi_a_sum <- phi_a_sum + kronecker(u_second_i, G_i)
      phi_b_sum <- phi_b_sum + as.vector(outer(B_Y[, i], u_bar_i))
    }

    # Stabilizer only handles floating-point singularity; no statistical
    # penalty is intended beyond the Gaussian ridge initialization.
    diag(phi_a_sum) <- diag(phi_a_sum) + ridge_em
    phi_vec <- tryCatch(
      solve(phi_a_sum, phi_b_sum),
      error = function(e) qr.solve(phi_a_sum, phi_b_sum)
    )
    phi_mat <- matrix(as.numeric(phi_vec), nrow = M, ncol = n_coef_blocks)
    alpha_mat <- phi_mat[, seq_len(R), drop = FALSE]
    colnames(alpha_mat) <- colnames(S)
    psi_coefs <- phi_mat[, R + seq_len(npc), drop = FALSE]

    # Expected residual sum of squares with updated mean and FPC basis,
    # moments from the E-step, as required by the Gaussian EM M-step.
    sigma_sse <- 0
    for (i in seq_len(I)) {
      G_i <- B_crossprod[, , i]
      mean_coef_i <- as.vector(alpha_mat %*% S[i, ] +
                      psi_coefs %*% scores[i, ])
      sse_i <- Y_sq[i] - 2 * sum(B_Y[, i] * mean_coef_i) +
        sum(mean_coef_i * (G_i %*% mean_coef_i))
      psi_quad_i <- crossprod(psi_coefs, G_i %*% psi_coefs)
      sigma_sse <- sigma_sse + max(sse_i, 0) + sum(score_cov[, , i] * psi_quad_i)
    }
    sigma2 <- max(sigma_sse / N, sigma2_min)

    error[iter] <- sum((alpha_mat - temp_alpha_coefs)^2) +
      sum((psi_coefs - temp_psi_coefs)^2) +
      (sigma2 - temp_sigma2)^2
    if (print.iter) {
      message("Gaussian FoSR EM iteration ", iter,
              ": error = ", signif(error[iter], 5),
              ", sigma2 = ", signif(sigma2, 5))
    }
    if (!is.finite(error[iter]) || !is.finite(sigma2)) {
      stop("Gaussian FoSR EM encountered non-finite values.")
    }
    if (error[iter] < error_thresh) break
  }
  # Recompute posterior scores using the final parameters, rather than the
  # preceding E-step, so returned subject templates are self-consistent.
  for (i in seq_len(I)) {
    G_i <- B_crossprod[, , i]
    s_i <- as.numeric(S[i, ])
    fixed_i <- as.vector(alpha_mat %*% s_i)
    psi_quad_i <- crossprod(psi_coefs, G_i %*% psi_coefs)
    Ci <- solve(diag(npc) + psi_quad_i / sigma2)
    scores[i, ] <- as.vector(Ci %*% crossprod(
      psi_coefs, B_Y[, i] - G_i %*% fixed_i
    ) / sigma2)
  }

  list(
    alpha_mat = alpha_mat,
    psi_coefs = psi_coefs,
    scores = scores,
    sigma2 = sigma2,
    error = error[seq_len(iter)]
  )
}

#' Covariate-Adjusted Gaussian Function-on-Scalar Regression
#'
#' Fits Gaussian functional data with linear, additive or mixed covariates,
#' time-varying fixed effects, and Gaussian functional random effects. Output
#' is compatible with `registr()` and `registr_MM()` through `subject_coefs`.
#'
#' @param data Long-form data with id, index, value and scalar covariates.
#' @param formula Formula such as value ~ age + BMI (no interactions).
#' @param M_spline Number of cubic time B-spline basis functions.
#' @param npc Number of functional random-effect components.
#' @param maxiter Maximum Gaussian EM iterations.
#' @param error_thresh Gaussian EM convergence tolerance.
#' @param print.iter Print iteration diagnostics.
#' @param seed Random initialization seed.
#' @param row_obj Optional row locations from data_clean().
#' @param max_init_rows Maximum rows used for Gaussian glmnet initialization.
#' @param covariate_model One of linear/additive/mixed.
#' @param M_spline_x Additive covariate B-spline basis dimension(s).
#' @param additive_cols Covariates modeled as additive smooth effects.
#' @param linear_cols Covariates modeled as linear effects.
#' @param lambda_init Gaussian ridge initialization penalty.
#' @param cores Reserved for interface compatibility; optimization currently serial.
#' @return An `fpca` object with fpca_type='variationalEM', family='gaussian',
#'   subject_coefs, sigma2 and the same covariate metadata as `fosr()`.
#' @export
fosr_gauss <- function(
    data, formula, M_spline, npc = 1,
    maxiter = 50, error_thresh = 1e-4,
    print.iter = FALSE, seed = 1988,
    row_obj = NULL, max_init_rows = 1e6,
    covariate_model = c("linear", "additive", "mixed"),
    M_spline_x = 5, additive_cols = NULL, linear_cols = NULL,
    lambda_init = 1e-4, cores = 1L
) {
  set.seed(seed)
  covariate_model <- match.arg(covariate_model)
  fml <- if (inherits(formula, "formula")) formula else stats::as.formula(formula)
  response_name <- all.vars(fml)[1]
  df <- as.data.frame(data)
  if (!("value" %in% names(df)) && !(response_name %in% names(df))) {
    stop("Response variable not found in data.")
  }
  if (!("value" %in% names(df))) {
    names(df)[match(response_name, names(df))] <- "value"
  }
  fml[[2]] <- as.name("value")
  if (!is.numeric(df$value) || any(!is.finite(df$value))) {
    stop("Gaussian response values must be finite numeric observations.")
  }

  if (is.null(row_obj)) {
    dat <- registr::data_clean(df)
    df <- dat$Y
    rows <- dat$Y_rows
  } else {
    rows <- as.data.frame(row_obj)
  }
  first0 <- as.integer(rows$first_row - 1L)
  last0 <- as.integer(rows$last_row - 1L)

  prep <- fosr_gauss_argPreparation(
    data = df, M_spline = M_spline, formula = fml, rows = rows,
    max_init_rows = max_init_rows, covariate_model = covariate_model,
    M_spline_x = M_spline_x, additive_cols = additive_cols,
    linear_cols = linear_cols, lambda_init = lambda_init
  )
  opt <- fosr_gauss_optimization(
    B_full = prep$B_full, S = prep$S,
    M_spline = M_spline, alpha_init = prep$alpha_init,
    rows = rows, Y_vec = df$value, npc = npc,
    maxiter = maxiter, error_thresh = error_thresh,
    print.iter = print.iter, seed = seed, cores = cores
  )

  alpha_mat <- opt$alpha_mat
  psi_coefs <- opt$psi_coefs
  scores_unorth <- opt$scores
  t_vec <- seq(min(df$index), max(df$index), length.out = 100)
  Theta_phi_mean <- splines::bs(
    t_vec, knots = prep$knots, degree = 3, intercept = TRUE,
    Boundary.knots = prep$Boundary.knots
  )
  a0 <- alpha_mat[, 1]
  aJ <- alpha_mat[, -1, drop = FALSE]
  colnames(aJ) <- prep$fixed_feature_names
  sbar <- matrix(colMeans(prep$S), ncol = 1,
                 dimnames = list(colnames(prep$S), NULL))
  alpha_coefs_pop <- as.vector(alpha_mat %*% sbar)

  subject_coefs <- alpha_mat %*% t(prep$S) +
                   psi_coefs %*% t(scores_unorth)
  colnames(subject_coefs) <- as.character(rows$id)
  fits <- fitted_values_by_subject_cpp(
    B_full = prep$B_full, subject_coefs = subject_coefs,
    first0 = first0, last0 = last0, cores = as.integer(cores)
  )
  fittedVals <- data.frame(id = df$id, index = df$index, value = as.numeric(fits))

  psi_svd <- svd(Theta_phi_mean %*% psi_coefs)
  efunctions <- psi_svd$u
  evalues <- psi_svd$d^2
  d_diag <- if (length(psi_svd$d) == 1L) {
    matrix(psi_svd$d, 1L, 1L)
  } else {
    diag(psi_svd$d)
  }
  scores_orth <- scores_unorth %*% psi_svd$v %*% d_diag
  xbar <- if (ncol(prep$X) > 0L) {
    xb <- colMeans(prep$X)
    matrix(xb, ncol = 1, dimnames = list(names(xb), NULL))
  } else {
    matrix(0, nrow = 0, ncol = 1)
  }

  surface_coefs_list <- lapply(prep$surface_infos, function(info) {
    aJ[, info$additive_feature_names, drop = FALSE]
  })
  surface_coefs <- if (length(surface_coefs_list) == 1L) {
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
  } else if (length(M_spline_x_out) == 1L) {
    M_spline_x_out <- unname(M_spline_x_out[[1]])
  }

  ret <- list(
    fpca_type = "variationalEM", # registr() compatibility; Gaussian EM is exact
    t_vec = t_vec, knots = prep$knots,
    Boundary.knots = prep$Boundary.knots,
    alpha = as.numeric(Theta_phi_mean %*% alpha_coefs_pop),
    efunctions = efunctions, evalues = evalues,
    npc = npc, scores = scores_orth,
    subject_coefs = subject_coefs,
    Yhat = fittedVals, Y = df,
    family = "gaussian", sigma2 = opt$sigma2,
    error = opt$error,
    covariate_model = prep$covariate_model,
    additive_cols = prep$additive_cols,
    linear_cols = prep$linear_cols,
    M_spline_x = M_spline_x_out,
    M_spline_x_by_additive = prep$M_spline_x_by_additive,
    a0_coefs = a0, aJ_coefs = aJ,
    surface_coefs = surface_coefs,
    surface_info = prep$surface_info,
    surface_coefs_list = surface_coefs_list,
    surface_infos = prep$surface_infos,
    linear_coefs = linear_coefs,
    linear_means = linear_means,
    covariate_names = prep$covariate_names,
    fixed_feature_names = prep$fixed_feature_names,
    alpha_mat = alpha_mat, Xbar = xbar, Sbar = sbar,
    Qbar = sbar, # legacy alias for backward compatibility
    init_n_subjects = prep$init_n_subjects,
    init_n_rows = prep$init_n_rows
  )
  class(ret) <- "fpca"
  ret
}
