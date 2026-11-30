# Covariate configuration and binomial FoSR.

test_that("check_covariates assigns linear, additive, and mixed effects", {
  linear <- check_covariates("X1", covariate_model = "linear")
  additive <- check_covariates("X1", covariate_model = "additive")
  mixed <- check_covariates(
    c("X1", "X2"), covariate_model = "mixed",
    linear_cols = "X1", additive_cols = "X2"
  )

  expect_equal(linear$linear_cols, "X1")
  expect_equal(additive$additive_cols, "X1")
  expect_equal(mixed$linear_cols, "X1")
  expect_equal(mixed$additive_cols, "X2")

  expect_error(
    check_covariates(c("X1", "X2"), covariate_model = "mixed"),
    "Mixed mode needs both"
  )
  expect_error(
    check_covariates(c("X1", "X2"), covariate_model = "mixed",
                     linear_cols = "X1", additive_cols = "X1"),
    "partition"
  )
})

test_that("subject features have the correct dimensions and numeric input", {
  subjects <- data.frame(
    X1 = rep(c(0, 1), each = 6),
    X2 = seq(-2, 2, length.out = 12)
  )
  obj <- prepare_subject_features(
    subject_df = subjects, covariate_names = c("X1", "X2"),
    covariate_model = "mixed", M_spline_x = 5,
    linear_cols = "X1", additive_cols = "X2"
  )

  expect_equal(nrow(obj$S), 12)
  expect_equal(ncol(obj$S), 1 + 1 + 5)
  expect_equal(unname(obj$S[, 1]), rep(1, 12))
  expect_equal(obj$linear_cols, "X1")
  expect_equal(obj$additive_cols, "X2")
  expect_true(max(abs(colMeans(obj$S[, -(1:2), drop = FALSE]))) < 1e-10)

  subjects$X1 <- factor(subjects$X1)
  expect_error(
    prepare_subject_features(subjects, c("X1", "X2"),
                             covariate_model = "mixed",
                             linear_cols = "X1", additive_cols = "X2"),
    "finite numeric"
  )
})

test_that("fosr returns finite binomial FPCA components", {
  Y <- simulate_covariate_unregistered_curves(
    I = 20, D = 80, seed = 2026
  )
  fit <- fosr(
    data = Y, formula = value ~ X1, M_spline = 8, npc = 1,
    covariate_model = "linear", maxiter = 30, cores = 1
  )

  expect_s3_class(fit, "fpca")
  expect_equal(fit$family, "binomial")
  expect_equal(fit$fpca_type, "variationalEM")
  expect_equal(dim(fit$subject_coefs), c(8, 20))
  expect_equal(nrow(fit$Yhat), nrow(Y))
  expect_true(all(is.finite(fit$Yhat$value)))
  expect_equal(fit$error[1], Inf)
  expect_true(all(is.finite(fit$error[-1])))
  expect_equal(fit$linear_cols, "X1")
})
