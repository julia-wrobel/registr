# Full covariate-adjusted registration: input validation and output contracts.

test_that("register_fosr checks family, formula and covariate assignments", {
  Y <- simulate_covariate_unregistered_curves(
    I = 10, D = 40, seed = 2026
  )

  expect_error(
    register_fosr(Y, family = "gamma"), "one of"
  )
  expect_error(
    register_fosr(Y, fpca_type = "two-step"),
    "only fpca_type"
  )
  expect_error(
    register_fosr(Y, x_cols = "X1", fosr_formula = value ~ X2),
    "x_cols must match"
  )
  expect_error(
    register_fosr(Y, x_cols = "X1", fosr_formula = value ~ X1,
                  fosr_covariate_model = "mixed"),
    "Mixed mode needs both"
  )
})

test_that("register_fosr returns valid binomial and Gaussian registration objects", {
  # Test both optimizer branches and both response families.
  cases <- list(
    list(family = "binomial", method = "MM"),
    list(family = "gaussian", method = "CO")
  )

  for (case in cases) {
    Y <- simulate_covariate_unregistered_curves(
      I = 20, D = 80, family = case$family, seed = 2026
    )
    fit <- register_fosr(
      Y = Y, Kt = 8, Kt_final = 8, Kh = 4,
      max_iterations = 2, npc = 1, family = case$family,
      x_cols = "X1", fosr_formula = value ~ X1,
      fosr_covariate_model = "linear",
      method_registration = case$method, cores = 1
    )

    expect_s3_class(fit, "registration")
    expect_equal(fit$family, case$family)
    expect_equal(fit$method_registration, case$method)
    expect_equal(fit$fpca_type, "variationalEM")
    expect_s3_class(fit$fpca_obj, "fpca")
    expect_equal(fit$fpca_obj$family, case$family)
    expect_equal(nrow(fit$Y), nrow(Y))
    expect_equal(nrow(fit$nu), 20)
    expect_true(all(is.finite(fit$Y$t_hat)))
    expect_true(all(is.finite(fit$loss)))
    expect_true(all(is.finite(fit$fpca_obj$subject_coefs)))
    if (case$family == "gaussian") {
      expect_true(is.finite(fit$fpca_obj$sigma2) && fit$fpca_obj$sigma2 > 0)
    }
  }
})

test_that("register_fosr supports additive and mixed covariates", {
  Y_add <- simulate_covariate_unregistered_curves(
    I = 20, D = 80, covariate_type = "continuous", seed = 2026
  )
  fit_add <- register_fosr(
    Y = Y_add, Kt = 8, Kh = 4, npc = 1,
    max_iterations = 2, x_cols = "X1",
    fosr_formula = value ~ X1,
    fosr_covariate_model = "additive", fosr_M_spline_x = 5,
    method_registration = "MM"
  )
  expect_equal(fit_add$fosr_additive_cols, "X1")
  expect_equal(fit_add$fpca_obj$covariate_model, "additive")
  expect_true(all(is.finite(fit_add$Y$t_hat)))

  # Surface prediction is a separate, internal analysis helper.
  surface <- predict_fosr_surface(
    fit_add$fpca_obj,
    t = seq(0.1, 0.9, length.out = 5),
    x = seq(-1, 1, length.out = 4)
  )
  expect_equal(nrow(surface), 5 * 4)
  expect_true(all(is.finite(surface$eta_fixed)))
  expect_true(all(surface$x_name == "X1"))

  Y_mix <- simulate_covariate_unregistered_curves(
    I = 20, D = 80, family = "gaussian", seed = 2026
  )
  set.seed(2027)
  X2 <- runif(length(unique(Y_mix$id)), -2, 2)
  Y_mix$X2 <- X2[match(Y_mix$id, unique(Y_mix$id))]
  fit_mix <- register_fosr(
    Y = Y_mix, Kt = 8, Kh = 4, npc = 1, family = "gaussian",
    max_iterations = 2, x_cols = c("X1", "X2"),
    fosr_formula = value ~ X1 + X2,
    fosr_covariate_model = "mixed",
    fosr_linear_cols = "X1", fosr_additive_cols = "X2",
    fosr_M_spline_x = 5, method_registration = "MM"
  )
  expect_equal(fit_mix$fosr_linear_cols, "X1")
  expect_equal(fit_mix$fosr_additive_cols, "X2")
  expect_equal(fit_mix$fpca_obj$covariate_model, "mixed")
  expect_true(all(is.finite(fit_mix$Y$t_hat)))
})
