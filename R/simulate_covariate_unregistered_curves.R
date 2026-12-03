#' Simulate mean curves
#'
#' Evaluate the latent mean using B-splines and a scalar covariate
#'
#' @param grid Time points at which to evaluate the mean curve.
#' @param covariate Scalar covariate value.
#' @param shift,scale Location and scale of the mean curve.
#' @return A numeric vector of latent mean values.
#'
mean_curve_cov <- function(grid, covariate = 0, shift = -2, scale = 3) {
  tstar <- seq(0, 1, length.out = length(grid))
  B <- splines::bs(tstar, df = 14, degree = 3, intercept = FALSE)
  b0c <- c(0, 0, 0.8, 1.5, 2, 1.5, 0.8, 0, 0, 0, 0, 0, 0, 0)
  b1c <- c(0, 0, 0, 0, 0, 0, 0, 0, 0.8, 1.2, 0.8, 0.4, 0, 0)
  mu <- shift + scale * as.numeric(
    B %*% b0c + covariate * (B %*% b1c)
  )
  approx(tstar, mu, xout = grid, rule = 2)$y
}


#' Generate an Inverse Warping Function
#'
#' Generates a monotone B-spline inverse warp with fixed endpoints.
#'
#' @param D Number of time points.
#' @param Kh Number of B-spline basis functions.
#' @param t_min,t_max Endpoints of the time domain.
#' @param seed Optional random seed.
#' @return A list with warped times `t` and spline coefficients `beta`.

make_warped_time <- function(D, Kh = 4, t_min = 0, t_max = 1, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  tstar <- seq(t_min, t_max, length.out = D)
  Theta_h <- splines::bs(
    tstar,
    df = Kh,
    intercept = TRUE,
    Boundary.knots = c(t_min, t_max)
  )
  beta <- rep(NA_real_, Kh)
  beta[1] <- t_min
  beta[Kh] <- t_max
  if (Kh > 2) {
    beta[2:(Kh - 1)] <- sort(runif(Kh - 2, t_min + 0.01, t_max - 0.01))
  }
  list(t = as.numeric(Theta_h %*% beta), beta = beta)
}

#' Generate a Subject-Level Covariate
#'
#' Draws a binary or continuous covariate for simulated subjects.
#'
#' @param I Number of subjects.
#' @param covariate_type Either "binary" or "continuous".
#' @param binary_prob Success probability for a binary covariate.
#' @param continuous_dist Either "uniform" or "normal".
#' @param continuous_range Lower and upper bounds for a uniform covariate.
#' @param continuous_mean,continuous_sd Mean and SD for a normal covariate.
#' @param standardize_continuous Whether to standardize continuous values.
#' @return A list with `X1`, `X1_raw`, and `covariate_type`.
#'
generate_covariate <- function(
    I,
    covariate_type = c("binary", "continuous"),
    binary_prob = 0.5,
    continuous_dist = c("uniform", "normal"),
    continuous_range = c(-2, 2),
    continuous_mean = 0,
    continuous_sd = 1,
    standardize_continuous = FALSE
) {
  covariate_type <- match.arg(covariate_type)
  continuous_dist <- match.arg(continuous_dist)
  if (covariate_type == "binary") {
    X1_raw <- rbinom(I, size = 1, prob = binary_prob)
    X1 <- as.numeric(X1_raw)
  } else {
    if (continuous_dist == "uniform") {
      X1_raw <- runif(I, min = continuous_range[1], max = continuous_range[2])
    } else {
      X1_raw <- rnorm(I, mean = continuous_mean, sd = continuous_sd)
    }
    if (standardize_continuous) {
      X1 <- as.numeric(scale(X1_raw))
    } else {
      X1 <- as.numeric(X1_raw)
    }
  }

  list(
    X1 = X1,
    X1_raw = X1_raw,
    covariate_type = covariate_type
  )
}

#' Construct Functional Random-Effect Basis
#'
#' Evaluates three Fourier basis functions on a time grid.
#'
#' @param grid Time points at which to evaluate the basis.
#' @return A matrix with three basis-function columns.
make_random_effect_basis <- function(grid) {
  Phi <- cbind(
    sqrt(2) * sin(2 * pi * grid),
    sqrt(2) * cos(2 * pi * grid),
    sqrt(2) * sin(4 * pi * grid)
  )
  colnames(Phi) <- paste0("phi", 1:3)
  Phi
}

#' Simulate Unregistered Curves with Covariate Effects
#'
#' Simulates binomial or Gaussian functional responses with covariate-dependent
#' mean curves, smooth functional random effects, and optional phase variation.
#' The default random-effect eigenvalues correspond to the former "medium" setting.
#'
#' @param I Number of subjects.
#' @param D Number of observations per subject.
#' @param Kh Number of B-spline basis functions for inverse warping.
#' @param phase_variation Whether to simulate subject-specific warping functions.
#' @param use_covariate Whether to include a covariate effect.
#' @param covariate_type Either "binary" or "continuous".
#' @param family Response family, either "binomial" or "gaussian".
#' @param sigma2 Residual variance for Gaussian responses. Default is 0.25.
#' @param binary_prob Success probability for a binary covariate.
#' @param continuous_dist Either "uniform" or "normal".
#' @param continuous_range Range for a uniform covariate.
#' @param continuous_mean,continuous_sd Mean and SD for a normal covariate.
#' @param standardize_continuous Whether to standardize the continuous covariate.
#' @param add_functional_random_effect Whether to include functional random effects.
#' @param lambda Length-three vector of eigenvalues for the functional random
#'   effects. Defaults to c(0.12, 0.06, 0.03).
#' @param seed Optional random seed.
#'
#' @return A long-format data frame containing id, index, value, the true
#'   registered time t, the latent means (latent_mean and latent_reg),
#'   random effects, covariates, and true random-effect scores. Attributes
#'   include beta_true, covariate_type, lambda, and xi_true.
#' @export
#'
#' @examples
#' Y <- simulate_covariate_unregistered_curves(I = 20, D = 100, seed = 2025)
#' head(Y)

simulate_covariate_unregistered_curves <- function(
    I = 500,
    D = 100,
    Kh = 4,
    phase_variation = TRUE,
    use_covariate = TRUE,
    family = c("binomial","gaussian"),
    sigma2 = 0.25,
    covariate_type = c("binary", "continuous"),
    binary_prob = 0.5,
    continuous_dist = c("uniform", "normal"),
    continuous_range = c(-2, 2),
    continuous_mean = 0,
    continuous_sd = 1,
    standardize_continuous = FALSE,
    add_functional_random_effect = TRUE,
    lambda = c(0.12, 0.06, 0.03),
    seed = NULL
) {
  family <- match.arg(family)
  if (!is.null(seed)) set.seed(seed)
  covariate_type <- match.arg(covariate_type)
  continuous_dist <- match.arg(continuous_dist)
  if (!is.numeric(lambda) || length(lambda) != 3L ||
      any(!is.finite(lambda)) || any(lambda < 0)) {
    stop("lambda must be a numeric vector of three nonnegative eigenvalues.")
  }
  grid <- seq(0, 1, length.out = D)
  if (use_covariate) {
    cov_obj <- generate_covariate(
      I,
      covariate_type,
      binary_prob,
      continuous_dist,
      continuous_range,
      continuous_mean,
      continuous_sd,
      standardize_continuous
    )
    X1_vec <- cov_obj$X1
    X1_raw_vec <- cov_obj$X1_raw
  } else {
    X1_vec <- rep(0, I)
    X1_raw_vec <- rep(0, I)
  }
  # No scalar multiplicative random effect.
  c_true_vec <- rep(1, I)

  # Rank-3 functional random effect scores: xi_ik ~ N(0, lambda_k).
  xi_mat <- if (add_functional_random_effect) {
    Z <- matrix(rnorm(I * 3), I, 3)
    sweep(Z, 2, sqrt(lambda), "*")
  } else {
    matrix(0, I, 3)
  }
  colnames(xi_mat) <- paste0("xi", 1:3)
  Yi_obs <- Yi_latent <- pi_true <- t_subj <- matrix(NA_real_, I, D)
  Yi_regis.true <- b_unreg_mat <- b_reg_mat <- matrix(NA_real_, I, D)
  beta_true <- matrix(NA_real_, I, Kh)
  for (i in seq_len(I)) {
    if (phase_variation) {
      tmp <- make_warped_time(
        D = D,
        Kh = Kh,
        t_min = 0,
        t_max = 1
      )
      t_subj[i, ] <- tmp$t
      beta_true[i, ] <- tmp$beta
    } else {
      t_subj[i, ] <- grid
      beta_true[i, ] <- c(
        0,
        rep(NA_real_, Kh - 2),
        1
      )
    }
    cov_i <- X1_vec[i]
    fixed_unreg <- c_true_vec[i] * mean_curve_cov(grid = t_subj[i, ], covariate = cov_i)
    fixed_reg <- c_true_vec[i] * mean_curve_cov(grid = grid, covariate = cov_i)
    b_unreg <- as.numeric(make_random_effect_basis(t_subj[i, ]) %*% xi_mat[i, ])
    b_reg <- as.numeric(make_random_effect_basis(grid) %*% xi_mat[i, ])
    b_unreg_mat[i, ] <- b_unreg
    b_reg_mat[i, ] <- b_reg
    Yi_latent[i, ] <- fixed_unreg + b_unreg
    Yi_regis.true[i, ] <- fixed_reg + b_reg
    if (family == "binomial"){
      pi_true[i, ] <- plogis(Yi_latent[i, ])
      Yi_obs[i, ] <- rbinom(D, 1, pi_true[i, ])
    }else{
      Yi_obs[i,] = rnorm(D, Yi_latent[i,],sqrt(sigma2))
    }

  }

  out <- data.frame(
    id = rep(seq_len(I), each = D),
    index = rep(grid, I),
    t = as.vector(t(t_subj)),
    value = as.vector(t(Yi_obs)),
    latent_mean = as.vector(t(Yi_latent)),
    latent_reg = as.vector(t(Yi_regis.true)),
    random_effect_unreg = as.vector(t(b_unreg_mat)),
    random_effect_reg = as.vector(t(b_reg_mat)),
    X1 = rep(X1_vec, each = D),
    X1_raw = rep(X1_raw_vec, each = D),
    c_true = rep(c_true_vec, each = D),
    xi1 = rep(xi_mat[, 1], each = D),
    xi2 = rep(xi_mat[, 2], each = D),
    xi3 = rep(xi_mat[, 3], each = D)
  )

  rownames(beta_true) <- as.character(seq_len(I))
  colnames(beta_true) <- paste0("b", seq_len(Kh))

  attr(out, "beta_true") <- beta_true
  attr(out, "covariate_type") <- covariate_type
  attr(out, "lambda") <- lambda
  attr(out, "xi_true") <- xi_mat

  out
}

