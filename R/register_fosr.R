#' Covariate-Adjusted Registration Using Function-on-Scalar Regression
#'
#' Performs covariate-adjusted registration by alternating FoSR estimation
#' with MM-type quadratic updates (MM) or constrained optimization (CO)
#' of inverse warping functions. Supports binomial responses via variational
#' logistic FoSR and Gaussian responses via Gaussian EM.
#'
#' @param Y Long-format data frame with `id`, `index`, `value`, and subject-level
#'   covariates. The response `value` must be numeric (0/1 for binomial), and
#'   covariates must be numeric, finite, and constant within each subject.
#'   Categorical covariates must be encoded as numeric dummy variables.
#' @param Kt Time B-spline dimension for alternating model and initial template.
#' @param Kh Inverse warping B-spline dimension.
#' @param family Either `"binomial"` or `"gaussian"`.
#' @param fpca_type FoSR estimation type, currently `"variationalEM"`.
#' @param max_iterations Maximum alternating iterations.
#' @param npc Number of functional random-effect components.
#' @param x_cols Character vector of covariate names matching the predictors
#'   in `fosr_formula`.
#' @param fosr_formula Formula with `value` as the response, e.g.,
#'   `value ~ X1` or `value ~ X1 + X2`. Only simple covariate terms are
#'   supported; an intercept is included automatically.
#' @param Kt_final Time B-spline dimension for the final FoSR refit.
#' @param method_registration Either `"MM"` or `"CO"`.
#' @param fosr_covariate_model One of `"linear"`, `"additive"`, or `"mixed"`.
#'   In mixed mode, specify both `fosr_linear_cols` and `fosr_additive_cols`.
#' @param fosr_M_spline_x Number of B-spline basis functions for each additive
#'   covariate; a single integer or one value per additive covariate.
#' @param fosr_additive_cols Names of continuous numeric covariates modeled
#'   additively, each requiring at least four distinct values.
#' @param fosr_linear_cols Names of covariates modeled linearly, including
#'   numeric dummy variables for categorical covariates. In mixed mode,
#'   linear and additive covariates must be disjoint and cover all `x_cols`.
#' @param verbose Verbosity level.
#' @param cores Number of CPU cores for supported parallel computations.
#' @param ... Additional arguments forwarded to the registration optimizer.
#'
#' @return A `registration` object with `fpca_obj`, `Y`, `time_warps`, `nu`,
#'   `loss`, `family`, `method_registration`, and `fpca_type = "variationalEM"`.
#' @author Linlin Wu, Jeff Goldsmith, Julia Wrobel
#' @export
#'
#' @examples
#' ### Binomial response: linear covariate
#' Y <- simulate_covariate_unregistered_curves(I = 20, D = 100, seed = 2026)
#' reg_linear <- register_fosr(
#'   Y = Y, Kt = 8, Kh = 4, npc = 2, max_iterations = 3,
#'   family = "binomial", x_cols = "X1", fosr_formula = value ~ X1,
#'   fosr_covariate_model = "linear", method_registration = "MM"
#' )
#'
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::ggplot(reg_linear$Y,
#'                   ggplot2::aes(x = tstar, y = t_hat, group = id)) +
#'     ggplot2::geom_line(alpha = 0.2) +
#'     ggplot2::ggtitle("Estimated warping functions")
#' }
#'
#' \donttest{
#' ### Binomial response: additive covariate
#' Y_add <- simulate_covariate_unregistered_curves(
#'   I = 20, D = 100, covariate_type = "continuous", seed = 2026
#' )
#' reg_add <- register_fosr(
#'   Y = Y_add, Kt = 8, Kh = 4, npc = 2, max_iterations = 3,
#'   family = "binomial", x_cols = "X1", fosr_formula = value ~ X1,
#'   fosr_covariate_model = "additive", fosr_M_spline_x = 5,
#'   method_registration = "MM"
#' )
#'
#' ### Binomial response: mixed linear and additive covariates
#' Y_mix <- simulate_covariate_unregistered_curves(I = 20, D = 100, seed = 2026)
#' set.seed(2027)
#' X2 <- runif(length(unique(Y_mix$id)), -2, 2)
#' Y_mix$X2 <- X2[match(Y_mix$id, unique(Y_mix$id))]
#' # X1 has a true linear effect; X2 is added to illustrate mixed-model syntax.
#' reg_mix <- register_fosr(
#'   Y = Y_mix, Kt = 8, Kh = 4, npc = 2, max_iterations = 3,
#'   family = "binomial", x_cols = c("X1", "X2"),
#'   fosr_formula = value ~ X1 + X2,
#'   fosr_covariate_model = "mixed",
#'   fosr_linear_cols = "X1", fosr_additive_cols = "X2",
#'   fosr_M_spline_x = 5, method_registration = "MM"
#' )
#' }
register_fosr <- function(
    Y, Kt = 8, Kh = 4, family = "binomial",
    max_iterations = 10, npc = 1, x_cols = NULL,
    fosr_formula = value ~ 1, Kt_final = Kt,
    method_registration = c("MM", "CO"),
    fosr_covariate_model = c("linear", "additive", "mixed"),
    fosr_M_spline_x = 5, fosr_additive_cols = NULL,
    fosr_linear_cols = NULL, verbose = 0, cores = 1L,
    fpca_type = "variationalEM", ...
) {
  family <- match.arg(family, c("binomial", "gaussian"))
  if (!identical(fpca_type, "variationalEM")) {
    stop("register_fosr() currently supports only fpca_type = 'variationalEM'.")
  }
  method_registration <- match.arg(method_registration)
  fosr_covariate_model <- match.arg(fosr_covariate_model)
  cores <- as.integer(cores)
  if (!is.finite(cores) || cores < 1L) stop("cores must be >= 1.")
  x_cols <- unique(as.character(x_cols))
  formula_cols <- all.vars(stats::delete.response(stats::terms(fosr_formula)))
  if (!setequal(x_cols, formula_cols)) {
    stop("x_cols must match the covariates in fosr_formula.")
  }

  spec <- check_covariates(
    covariate_names = x_cols,
    covariate_model = fosr_covariate_model,
    additive_cols = fosr_additive_cols,
    linear_cols = fosr_linear_cols
  )
  fosr_additive_cols <- spec$additive_cols
  fosr_linear_cols <- spec$linear_cols

  dat <- registr::data_clean(Y)
  Y <- dat$Y
  rows <- dat$Y_rows
  Y$tstar <- Y$index

  time_warps <- vector("list", max_iterations + 2L)
  time_warps[[1L]] <- Y$index
  loss_vec <- rep(NA_real_, max_iterations + 1L)
  fosr_fun <- if (family == "binomial") fosr else fosr_gauss

  # The initial templates are always covariate-adjusted; MM and CO use
  # the same ridge-based templates, but different registration optimizers.
  if (verbose > 0) {
    message("Initial registration (", family, ", ", method_registration, ")...")
  }
  if (method_registration == "MM") {
    registr_step <- registr_MM(
      Y = Y, Kt = Kt, Kh = Kh, family = family,
      row_obj = rows, x_cols = x_cols,
      covariate_model = fosr_covariate_model,
      M_spline_x = fosr_M_spline_x,
      additive_cols = fosr_additive_cols,
      linear_cols = fosr_linear_cols, ...
    )
  } else {
    init_template <- build_initial_template_by_covariates(
      Y_raw = Y, Kt = Kt, x_cols = x_cols,
      covariate_model = fosr_covariate_model,
      M_spline_x = fosr_M_spline_x,
      additive_cols = fosr_additive_cols,
      linear_cols = fosr_linear_cols,
      family = family
    )
    init_obj <- list(
      Y = Y,
      knots = init_template$knots,
      subject_coefs = init_template$subject_coefs,
      fpca_type = fpca_type
    )
    registr_step <- registr::registr(
      obj = init_obj, Y = Y, Kt = Kt, Kh = Kh,
      family = family, row_obj = rows, cores = cores,
      verbose = verbose, ...
    )
  }
  time_warps[[2L]] <- registr_step$Y$index
  loss_vec[1L] <- registr_step$loss

  iter <- 1L
  delta <- rep(NA_real_, max_iterations)
  delta[1L] <- 1e2
  while (iter < max_iterations && delta[iter] > 1e-4) {
    if (verbose > 0) message("Iteration: ", iter)
    fpca_step <- fosr_fun(
      data = registr_step$Y,
      formula = fosr_formula,
      M_spline = Kt, npc = npc,
      maxiter = 50, error_thresh = 1e-4,
      print.iter = (verbose > 1), seed = 1988 + iter,
      row_obj = rows,
      covariate_model = fosr_covariate_model,
      M_spline_x = fosr_M_spline_x,
      additive_cols = fosr_additive_cols,
      linear_cols = fosr_linear_cols, cores = cores
    )

    if (method_registration == "MM") {
      registr_step <- registr_MM(
        obj = fpca_step, Kt = Kt, Kh = Kh,
        family = family, row_obj = rows,
        nu = registr_step$nu, x_cols = x_cols, ...
      )
    } else {
      registr_step <- registr::registr(
        obj = fpca_step, Kt = Kt, Kh = Kh,
        family = family, row_obj = rows,
        beta = registr_step$hinv_beta, cores = cores,
        verbose = verbose, ...
      )
    }
    time_warps[[iter + 2L]] <- registr_step$Y$index
    loss_vec[iter + 1L] <- registr_step$loss
    delta[iter + 1L] <- mean(
      (time_warps[[iter + 2L]] - time_warps[[iter + 1L]])^2,
      na.rm = TRUE
    )
    iter <- iter + 1L
  }

  # Final family-specific FoSR fit at the registered times.
  if (verbose > 0) message("Final FoSR (", family, ")...")
  fpca_final <- fosr_fun(
    data = registr_step$Y, formula = fosr_formula,
    M_spline = Kt_final, npc = npc,
    maxiter = 50, error_thresh = 1e-4,
    print.iter = (verbose > 1), seed = 1988 + iter,
    row_obj = rows, covariate_model = fosr_covariate_model,
    M_spline_x = fosr_M_spline_x,
    additive_cols = fosr_additive_cols,
    linear_cols = fosr_linear_cols, cores = cores
  )

  Y$t_hat <- registr_step$Y$index
  if (method_registration == "MM") {
    nu_df <- as.data.frame(t(registr_step$nu))
  } else {
    beta_full <- registr_step$hinv_beta
    beta_full <- beta_full[, as.character(rows$id), drop = FALSE]
    nu_df <- as.data.frame(t(beta_full[2:(Kh - 1L), , drop = FALSE]))
  }
  nu_df$id <- rows$id

  ret <- list(
    fpca_obj = fpca_final, Y = Y,
    time_warps = Filter(Negate(is.null), time_warps),
    loss = loss_vec[!is.na(loss_vec)],
    family = family,
    fpca_type = fpca_type,
    nu = nu_df,
    delta = delta[!is.na(delta)],
    fosr_covariate_model = fosr_covariate_model,
    fosr_M_spline_x = fosr_M_spline_x,
    fosr_additive_cols = fosr_additive_cols,
    fosr_linear_cols = fosr_linear_cols,
    method_registration = method_registration
  )
  class(ret) <- "registration"
  ret
}
