#' Construct a Centered Covariate Spline Basis
#'
#' Builds and centers a cubic B-spline basis for an additive covariate.
#'
#' @param x Numeric vector of observed covariate values.
#' @param M_spline_x Number of B-spline basis functions for the covariate.
#' @param degree_x Degree of the covariate B-splines.
#' @return A list containing the centered and raw bases (\code{basis},
#' \code{raw_basis}), their column means (\code{center}), spline knots,
#' boundary knots, degree, basis dimension, and covariate range and mean.
make_x_spline_basis <- function(x, M_spline_x = 5, degree_x = 3) {
  x <- as.numeric(x)
  if (any(!is.finite(x)) || length(unique(x)) < 4) {
    stop("An additive covariate needs at least four distinct finite values.")
  }
  Bx_obj <- splines::bs(
    x, df = M_spline_x, degree = degree_x, intercept = FALSE
  )
  Bx_raw <- unclass(Bx_obj)
  center <- colMeans(Bx_raw)
  list(
    basis = sweep(Bx_raw, 2, center, "-"),
    raw_basis = Bx_raw,
    center = center,
    knots = attr(Bx_obj, "knots"),
    Boundary.knots = attr(Bx_obj, "Boundary.knots"),
    degree = degree_x,
    M_spline_x = ncol(Bx_raw),
    x_range = range(x),
    x_mean = mean(x)
  )
}

#' Evaluate a Centered Covariate Spline Basis
#'
#' Evaluates a previously fitted additive-covariate basis at new values,
#' using the original centering constants.
#'
#' @inheritParams make_x_spline_basis
#' @param surface_info Spline metadata returned by
#' \code{prepare_subject_features()}.
#' @return A matrix of centered B-spline basis values.
eval_x_spline_basis <- function(x, surface_info) {
  Bx <- splines::bs(
    as.numeric(x),
    knots = surface_info$knots,
    degree = surface_info$degree,
    intercept = FALSE,
    Boundary.knots = surface_info$Boundary.knots
  )
  sweep(unclass(Bx), 2, surface_info$center, "-")
}

#' Check the Covariate Specification
#'
#' Checks and completes the assignment of covariates to linear and additive
#' effects under the selected model.
#'
#' @param covariate_names Character vector of covariate names.
#' @param covariate_model One of \code{"linear"}, \code{"additive"}, or
#' \code{"mixed"}.
#' @param additive_cols Character vector of additive covariate names.
#' @param linear_cols Character vector of linear covariate names.
#' @return A list with \code{covariate_model}, \code{additive_cols}, and
#' \code{linear_cols}.
check_covariates <- function(
    covariate_names,
    covariate_model = c("linear", "additive", "mixed"),
    additive_cols = NULL,
    linear_cols = NULL
) {
  covariate_model <- match.arg(covariate_model)
  covariate_names <- unique(as.character(covariate_names))
  additive_cols <- unique(as.character(additive_cols))
  linear_cols <- unique(as.character(linear_cols))

  if (covariate_model == "linear") {
    if (length(additive_cols)) {
      stop("Linear mode cannot have additive covariates.")
    }
    if (!length(linear_cols)) linear_cols <- covariate_names

  } else if (covariate_model == "additive") {
    if (length(linear_cols)) {
      stop("Additive mode cannot have linear covariates.")
    }
    if (!length(additive_cols)) additive_cols <- covariate_names

  } else if (!length(additive_cols) || !length(linear_cols)) {
    stop("Mixed mode needs both additive_cols and linear_cols.")
  }

  if (covariate_model == "additive" && !length(additive_cols)) {
    stop("Additive mode needs at least one covariate.")
  }

  if (length(intersect(additive_cols, linear_cols)) ||
      !setequal(c(additive_cols, linear_cols), covariate_names)) {
    stop("additive_cols and linear_cols must partition the formula covariates.")
  }

  list(
    covariate_model = covariate_model,
    additive_cols = additive_cols,
    linear_cols = linear_cols
  )
}

#' Resolve Additive Spline Basis Dimensions
#'
#' Matches user-supplied basis dimensions to additive covariates.
#'
#' @param M_spline_x A scalar, a vector with one entry per additive
#' covariate, or a named vector of basis dimensions.
#' @inheritParams check_covariates
#' @return A named integer vector of basis dimensions for additive covariates.
resolve_additive_basis_sizes <- function(M_spline_x, additive_cols) {
  if (!length(additive_cols)) {
    return(setNames(integer(0), character(0)))
  }
  if (!is.null(names(M_spline_x))) {
    sizes <- M_spline_x[additive_cols]
  } else if (length(M_spline_x) == 1) {
    sizes <- rep(M_spline_x, length(additive_cols))
  } else if (length(M_spline_x) == length(additive_cols)) {
    sizes <- M_spline_x
  } else {
    stop("M_spline_x must be a scalar or one value per additive covariate.")
  }
  if (anyNA(sizes) || any(!is.finite(sizes)) ||
      any(sizes < 3) || any(sizes != as.integer(sizes))) {
    stop("Each additive basis size must be an integer >= 3.")
  }
  setNames(as.integer(sizes), additive_cols)
}

#' Prepare Subject-Level Covariate Features
#'
#' Constructs the fixed-effect design matrix and stores the spline metadata
#' needed to evaluate additive effects.
#'
#' @param subject_df Data frame with one row per subject and the selected
#' covariates.
#' @inheritParams check_covariates
#' @inheritParams resolve_additive_basis_sizes
#' @return A list containing the subject-level matrices \code{S},
#' \code{X}, and \code{fixed_features}; feature names;
#' covariate specifications; and additive spline metadata
#' (\code{surface_infos} and, for one additive covariate,
#' \code{surface_info}).
prepare_subject_features <- function(
    subject_df,
    covariate_names,
    covariate_model = c("linear", "additive", "mixed"),
    M_spline_x = 5,
    additive_cols = NULL,
    linear_cols = NULL
) {
  spec <- check_covariates(
    covariate_names, covariate_model, additive_cols, linear_cols
  )
  additive_cols <- spec$additive_cols
  linear_cols <- spec$linear_cols
  cols <- c(linear_cols, additive_cols)
  I <- nrow(subject_df)

  # All covariates are finite numeric variables.
  if (length(cols) && (!all(cols %in% names(subject_df)) ||
                       !all(vapply(subject_df[cols], function(x) {
                         is.numeric(x) && all(is.finite(x))
                       }, logical(1))))) {
    stop("All specified covariates must exist and contain finite numeric values.")
  }

  sizes <- resolve_additive_basis_sizes(M_spline_x, additive_cols)
  additive_blocks <- vector("list", length(additive_cols))
  surface_infos <- vector("list", length(additive_cols))
  names(additive_blocks) <- additive_cols
  names(surface_infos) <- additive_cols
  # Center each additive basis separately.
  for (col in additive_cols) {
    bx <- make_x_spline_basis(subject_df[[col]], sizes[[col]])
    feature_names <- paste0(col, "_basis", seq_len(ncol(bx$basis)))
    additive_blocks[[col]] <- bx$basis
    colnames(additive_blocks[[col]]) <- feature_names
    surface_infos[[col]] <- c(
      list(
        x_name = col,
        linear_cols = linear_cols,
        centered = TRUE,
        additive_feature_names = feature_names,
        linear_feature_names = linear_cols
      ),
      bx[c(
        "center", "knots", "Boundary.knots",
        "degree", "M_spline_x", "x_range", "x_mean"
      )]
    )
  }
  linear_mat <- if (length(linear_cols)) {
    as.matrix(subject_df[, linear_cols, drop = FALSE])
  } else {
    matrix(numeric(0), nrow = I, ncol = 0)
  }
  fixed_features <- if (length(cols)) {
    do.call(cbind, c(list(linear_mat), additive_blocks))
  } else {
    matrix(numeric(0), nrow = I, ncol = 0)
  }
  storage.mode(fixed_features) <- "double"
  # Row i is s_i^T in the paper; S has dimension I x R.
  S <- cbind(`(Intercept)` = rep(1, I), fixed_features)
  X <- if (length(cols)) {
    as.matrix(subject_df[, cols, drop = FALSE])
  } else {
    matrix(numeric(0), nrow = I, ncol = 0)
  }
  list(
    S = S,
    X = X,
    fixed_features = fixed_features,
    fixed_feature_names = colnames(fixed_features),
    covariate_names = colnames(X),
    covariate_model = spec$covariate_model,
    additive_cols = additive_cols,
    linear_cols = linear_cols,
    M_spline_x_by_additive = sizes,
    surface_infos = surface_infos,
    surface_info = if (length(additive_cols) == 1) {
      surface_infos[[1]]
    } else {
      NULL
    }
  )
}

