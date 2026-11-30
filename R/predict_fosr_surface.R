#' Predict a Fixed-Effect Surface from a VL-FoSR Fit
#'
#' Evaluates the fixed-effect linear predictor over time and one selected
#' additive covariate while holding other covariates fixed. Used to plot
#' time-by-covariate surfaces; it does not participate in FoSR estimation
#' or registration. It also works for Gaussian FoSR objects.
#'
#' @param object A fitted object returned by \code{fosr()} or \code{fosr_gauss()}.
#' @param t Numeric vector of time points; defaults to \code{object$t_vec}.
#' @param x Values of the additive covariate to vary; defaults to a grid
#' over its observed range.
#' @param linear_values Optional named values for the linear covariates.
#' @param additive_values Optional named values for additive covariates
#' held fixed.
#' @param varying_additive Name of the additive covariate to vary; by
#' default, the first additive covariate.
#' @return A data frame with \code{t}, \code{x}, \code{surface_effect},
#' \code{other_additive_adjustment}, \code{linear_adjustment},
#' \code{eta_fixed} (on the linear predictor scale; logit for binomial,
#' Gaussian response mean for Gaussian), and \code{x_name}.
predict_fosr_surface <- function(
    object,
    t = object$t_vec,
    x = NULL,
    linear_values = NULL,
    additive_values = NULL,
    varying_additive = NULL
) {
  infos <- object$surface_infos

  if (!length(infos)) {
    stop("The model has no additive covariates.")
  }
  if (is.null(varying_additive)) {
    varying_additive <- names(infos)[1]
  }

  chosen <- infos[[varying_additive]]
  if (is.null(chosen)) {
    stop("Unknown varying_additive.")
  }

  if (is.null(x)) {
    x <- seq(
      chosen$x_range[1],
      chosen$x_range[2],
      length.out = 100
    )
  }
  x <- as.numeric(x)

  # Hold other additive covariates at their sample means.
  held <- vapply(
    infos, function(info) info$x_mean, numeric(1)
  )

  if (length(additive_values)) {
    if (is.null(names(additive_values)) ||
        !all(names(additive_values) %in% names(infos))) {
      stop("additive_values must be named by additive covariates.")
    }

    held[names(additive_values)] <- as.numeric(additive_values)
  }
  Bt <- splines::bs(
    t,
    knots = object$knots,
    degree = 3,
    intercept = TRUE,
    Boundary.knots = object$Boundary.knots
  )
  Bx <- eval_x_spline_basis(x, chosen)
  chosen_effect <- Bt %*%
    object$surface_coefs_list[[varying_additive]] %*%
    t(Bx)
  other_effect_t <- rep(0, length(t))
  for (name in setdiff(names(infos), varying_additive)) {
    bx_held <- eval_x_spline_basis(
      held[[name]], infos[[name]]
    )

    other_effect_t <- other_effect_t + as.numeric(
      Bt %*% object$surface_coefs_list[[name]] %*% t(bx_held)
    )
  }
  # Hold linear covariates at their sample means.
  linear_effect_t <- rep(0, length(t))
  if (length(object$linear_cols)) {
    if (is.null(linear_values)) {
      linear_values <- object$linear_means
    }
    if (is.null(names(linear_values))) {
      names(linear_values) <- object$linear_cols
    }
    if (!all(object$linear_cols %in% names(linear_values))) {
      stop("Missing linear_values for some linear covariates.")
    }
    linear_effect_t <- as.numeric(
      Bt %*% object$linear_coefs %*%
        matrix(
          as.numeric(linear_values[object$linear_cols]),
          ncol = 1
        )
    )
  }
  baseline_t <- as.numeric(Bt %*% object$a0_coefs) +
    other_effect_t + linear_effect_t
  total <- sweep(chosen_effect, 1, baseline_t, "+")
  out <- expand.grid(t = t, x = x)
  out$surface_effect <- as.numeric(chosen_effect)
  out$other_additive_adjustment <- rep(
    other_effect_t, times = length(x)
  )
  out$linear_adjustment <- rep(
    linear_effect_t, times = length(x)
  )
  out$eta_fixed <- as.numeric(total)
  out$x_name <- varying_additive
  out
}
