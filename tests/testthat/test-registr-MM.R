# Family-specific MM-type registration.

test_that("registr_MM rejects a warping basis with too few functions", {
  Y <- simulate_covariate_unregistered_curves(
    I = 10, D = 40, seed = 2026
  )
  expect_error(registr_MM(Y = Y, Kh = 3), "Kh must be at least 4")
})

test_that("registr_MM returns monotone warps and a finite loss", {
  for (fam in c("binomial", "gaussian")) {
    Y <- simulate_covariate_unregistered_curves(
      I = 12, D = 60, family = fam, seed = 2026
    )
    fit <- registr_MM(
      Y = Y, Kt = 8, Kh = 4, family = fam,
      x_cols = "X1", covariate_model = "linear",
      mm_max_iter = 3
    )

    expect_equal(fit$family, fam)
    expect_equal(nrow(fit$Y), nrow(Y))
    expect_equal(dim(fit$nu), c(2, 12))
    expect_true(is.finite(fit$loss))
    expect_true(all(is.finite(fit$Y$index)))

    warps <- split(fit$Y$index, fit$Y$id)
    expect_true(all(vapply(warps, function(z) all(diff(z) >= -1e-6), logical(1))))
    expect_equal(
      as.numeric(tapply(fit$Y$index, fit$Y$id, min)),
      as.numeric(tapply(Y$index, Y$id, min)), tolerance = 1e-6
    )
    expect_equal(
      as.numeric(tapply(fit$Y$index, fit$Y$id, max)),
      as.numeric(tapply(Y$index, Y$id, max)), tolerance = 1e-6
    )
  }
})
