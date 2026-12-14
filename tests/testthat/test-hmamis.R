test_that("the true-log profile bounds enclose analytical cases", {
  options <- HDEL:::.as_legacy_solver_options(SolverControl())
  plateau <- HDEL:::hmamis_profile_cpp(matrix(c(-2, 0, 2), 3), 0.5, 1e-5, options)
  expect_true(plateau$certified)
  expect_true(plateau$plateau)
  expect_equal(plateau$log_kernel, 0)

  fit <- HDEL:::hmamis_profile_cpp(matrix(2, 3, 1), 0.5, 1e-5, options)
  value <- 3 * (log(4) - 0.75)
  expect_true(fit$certified)
  expect_false(fit$plateau)
  expect_lte(fit$lower, value)
  expect_gte(fit$upper, value)
  expect_lte(fit$gap, 1e-5)
})

test_that("bounded RHS density and activity agree with separate quadrature", {
  expect_error(Prior(family = "rhs", dim = 20L, s0 = 20L), "s0")
  for (s0 in c(1L, 7L, 19L)) {
    prior <- HDEL:::.resolve_hmamis_prior(Prior(family = "rhs", dim = 20, s0 = s0),
                                         n = 14L, p = 20L)
    x <- c(-2, -0.15, 0.002, 1.1)
    actual <- HDEL:::.hmamis_rhs_log_density(x, prior, activity = TRUE)
    integrate_x <- function(point, activity = FALSE) {
      stats::integrate(function(u) {
        local <- tan(pi * u / 2)
        v <- 1 / (1 / prior$slab^2 + 1 / (prior$tau * local)^2)
        result <- stats::dnorm(point, sd = sqrt(v))
        if (activity) result <- result * (prior$n * v / (1 + prior$n * v))
        result
      }, 0, 1, subdivisions = 1000L, rel.tol = 1e-10, abs.tol = 1e-12)$value
    }
    denominator <- vapply(x, integrate_x, numeric(1))
    numerator <- vapply(x, integrate_x, numeric(1), activity = TRUE)
    expect_equal(as.numeric(actual), log(denominator / prior$normalizer), tolerance = 2e-8)
    expect_equal(attr(actual, "activity"), numerator / denominator, tolerance = 2e-8)
  }
})


test_that("HMAMIS preview does not display unverified coefficients", {
  fit <- HDEL:::.make_hmamis_result(
    c(0, 1), matrix(0, 2L, 1L), c(0, 0.1), 2L, 0, 0, 1L,
    "profile_failed", FALSE
  )
  display <- paste(capture.output(show(fit)), collapse = "\n")
  expect_match(display, "profile_failed", fixed = TRUE)
  expect_match(display, "Numerical checks  : not passed", fixed = TRUE)
  expect_false(grepl("Sparse estimates", display, fixed = TRUE))
})
