test_that("compiled solver entry points are registered", {
  expect_true(is.function(HDEL:::beta_solver))
  expect_true(is.function(HDEL:::lam_solve))
  expect_true(is.function(HDEL:::inference_bridge))
})

test_that("lam_solve exposes a consistent convergence and KKT contract", {
  set.seed(12003)
  x <- matrix(stats::rnorm(80), nrow = 40, ncol = 2)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")
  fit <- HDEL:::lam_solve(
    colMeans(x), moment_fun, nu = 0.2,
    opt_list = list(target_gap = 1e-6, MAX_NT_ITER = 600L),
    verbose = FALSE
  )

  expect_identical(fit$converged, fit$converge)
  expect_identical(fit$iterations, fit$niter)
  expect_identical(fit$stop_reason, fit$status)
  expect_true(is.logical(fit$kkt_passed))
  expect_true(is.finite(fit$kkt_residual))
  expect_true(is.finite(fit$kkt_threshold))
  expect_true(is.finite(fit$scale_invariant_kkt_residual))
  expect_true(is.finite(fit$scale_invariant_kkt_threshold))
  expect_true(is.logical(fit$domain_valid))
  expect_true(is.finite(fit$min_predictor))
  expect_true(is.character(fit$route_stage))
})

test_that("legacy OPTIM reports successful and failed inner routes", {
  set.seed(2)
  x <- matrix(stats::rnorm(60), nrow = 30, ncol = 2)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")

  successful <- HDEL:::beta_solver(
    c(0.2, -0.1), moment_fun, nu = 0.1, tau = 0.01,
    opt_list = list(
      max_iter = 3L, tolerance = 10, simple_fd = TRUE,
      MAX_NT_ITER = 400L
    ),
    method = "OPTIM"
  )
  expect_true(successful$converged)
  expect_identical(successful$status, "legacy_parameter_change")
  expect_identical(successful$niter, 1L)
  expect_length(successful$val_iter, successful$niter)
  expect_false(successful$diagnostics$full_stationarity_assessed)
  expect_equal(successful$diagnostics$inner_failures, 0)

  failed <- HDEL:::beta_solver(
    c(3, 3), moment_fun, nu = 0, tau = 0.01,
    opt_list = list(
      max_iter = 3L, simple_fd = TRUE, MAX_NT_ITER = 0L,
      ipm_fallback = FALSE, ipm_boundedness_check = FALSE
    ),
    method = "OPTIM"
  )
  expect_false(failed$converged)
  expect_identical(failed$status, "inner_solver_failure")
  expect_identical(failed$niter, 0L)
  expect_length(failed$val_iter, 0L)
  expect_equal(failed$diagnostics$inner_failures, 1)
  expect_identical(
    failed$diagnostics$failed_inner_status, "fallback_exhausted"
  )
})
