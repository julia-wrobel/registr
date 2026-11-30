# Gaussian FoSR uses the identity link and returns an estimated residual variance.

test_that("fosr_gauss returns finite Gaussian FPCA components", {
  Y <- simulate_covariate_unregistered_curves(
    I = 20, D = 80, family = "gaussian", sigma2 = 0.25,
    seed = 2026
  )
  # Use the true registered times to isolate Gaussian FoSR from registration.
  Y$index <- Y$t

  fit <- fosr_gauss(
    data = Y, formula = value ~ X1, M_spline = 8, npc = 1,
    covariate_model = "linear", maxiter = 30, cores = 1
  )

  expect_s3_class(fit, "fpca")
  expect_equal(fit$family, "gaussian")
  expect_equal(fit$fpca_type, "variationalEM")
  expect_equal(dim(fit$subject_coefs), c(8, 20))
  expect_equal(nrow(fit$Yhat), nrow(Y))
  expect_true(all(is.finite(fit$Yhat$value)))
  expect_true(is.numeric(fit$sigma2) && length(fit$sigma2) == 1)
  expect_true(is.finite(fit$sigma2) && fit$sigma2 > 0)
  expect_true(all(is.finite(fit$error)))
})

test_that("fosr_gauss validates numeric Gaussian observations", {
  Y <- simulate_covariate_unregistered_curves(
    I = 10, D = 40, family = "gaussian", seed = 2026
  )
  Y$value <- as.character(Y$value)

  expect_error(
    fosr_gauss(data = Y, formula = value ~ X1,
               M_spline = 8, npc = 1),
    "finite numeric"
  )
})
