interval_problem <- function(method, ...) {
  x <- cbind(rep(c(-0.25, 0.25), 10L), rep(c(0.15, -0.15), 10L))
  moment <- Moment(g = function(theta, x) {
    sweep(x, 2L, 0.01 * (theta - 8), "-")
  }, x = x)
  ELproblem(moment, theta0 = c(a = 8, b = 8), method = method,
            tuning = 0.4, prior = Prior(mu = c(8, 8), Sigma = diag(2)), ...)
}

interval_control <- function(interval = NULL, ...) {
  SolverControl(sampling = c(list(
    bounds = interval, mh_iterations = 60L, burn_in = 5L,
    mh_proposal_scale = 0.4, mamis_iterations = 2L, initial_batch_size = 80L,
    batch_increment = 5L, mamis_initial_covariance_scale = 0.2,
    mamis_stage_minimum_ess_fraction = 0
  ), list(...)), parallel = list(workers = 1L))
}

test_that("default MH and MAMIS allow valid starting values beyond the old box", {
  for (method in c("MH", "MAMIS")) {
    fit <- psolve(interval_problem(method), start_strategy = "user",
                  control = interval_control(), seed = 741L)
    expect_identical(diagnostics(fit)$parameter_bound, 100)
    expect_true(all(abs(diagnostics(fit)$start$actual) > 5))
    expect_equal(diagnostics(fit)$domain_rejections, 0)
    expect_true(all(rowMeans(parameter_draws(fit)) > 5))
  }
})

test_that("MH rejects and MAMIS gives zero weight to draws outside the user's interval", {
  limits <- rbind(c(7.5, 8.4), c(7.8, 8.5))
  in_bounds <- function(x) {
    colSums(x < limits[, 1L] | x > limits[, 2L]) == 0L
  }
  control <- interval_control(limits)
  mh <- psolve(interval_problem("MH", parameter_bound = NULL), control = control,
               start_strategy = "user", seed = 1111L)
  expect_true(all(in_bounds(parameter_draws(mh))))
  expect_gt(diagnostics(mh)$domain_rejections, 0)

  mamis <- psolve(interval_problem("MAMIS", parameter_bound = NULL), control = control,
                  start_strategy = "user", seed = 1111L)
  inside <- in_bounds(parameter_draws(mamis))
  weights <- importance_weights(mamis)
  expect_gt(sum(!inside), 0L)
  expect_equal(diagnostics(mamis)$domain_rejections, sum(!inside))
  expect_true(all(weights[!inside] == 0))
  expect_equal(sum(weights[inside]), 1)
  expect_equal(diagnostics(mamis)$bounds, limits)
})

test_that("intervals are validated and automatic starts respect the configured domain", {
  expect_error(interval_control(c(2, 1)), "lower < upper")
  expect_error(interval_control(c(NA_real_, 1)), "sampling\\$bounds")
  expect_error(SolverControl(sampling = list(parameter_interval = c(0, 1))),
               "Unknown sampling control.*parameter_interval")
  expect_error(interval_control(c(-Inf, 1), parameter_bound = 6), "not both")
  expect_s4_class(interval_control(c(-Inf, 8.5)), "SolverControl")
  problem <- interval_problem("MH", parameter_bound = NULL)
  expect_error(psolve(problem, control = interval_control(matrix(1:6, ncol = 2))),
               "one row per parameter")
  expect_error(psolve(problem, control = interval_control(c(7, 9)),
                      solveropt = list(beta_bound = 10)), "not both")
  expect_error(psolve(problem, theta0 = c(6, 8), start_strategy = "user",
                      control = interval_control(c(7, 9))), "outside the configured domain")
  quiet <- ELproblem(
    Moment(g = function(theta, x) {
      stopifnot(all(theta >= 2), all(theta <= 3))
      x
    }, x = cbind(c(1, -1), c(-1, 1))),
    parameter_dim = 2L, method = "MH", tuning = 0.4,
    control = interval_control(c(2, 3))
  )
  prepared <- HDEL:::.prepare_problem_start(quiet, quiet@theta0)
  expect_equal(unname(prepared$value), c(2, 2))
  expect_true(prepared$diagnostics$seed_projected)
  expect_equal(unname(prepared$diagnostics$seed), c(0, 0))
  expect_equal(unname(prepared$diagnostics$moment_anchor), c(2, 2))
})
