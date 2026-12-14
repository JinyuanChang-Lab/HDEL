make_mh_chain_problem <- function(guard = FALSE) {
  set.seed(12101)
  n <- 24L
  x <- matrix(stats::rnorm(n * 6L), nrow = n)
  moment <- Moment(
    g = function(theta, x) {
      if (guard && theta[1L] > 5) {
        stop("intentional invalid starting value")
      }
      cbind(
        x[, 1L] - theta[1L], x[, 2L] - theta[2L],
        x[, 3L] - theta[1L], x[, 4L] - theta[2L],
        x[, 5L] - theta[1L], x[, 6L] - theta[2L]
      )
    },
    x = x
  )
  ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MH", tuning = 0.2
  )
}

make_mh_chain_control <- function(iterations = 30L, burn_in = 10L) {
  SolverControl(sampling = list(
    mh_iterations = iterations,
    burn_in = burn_in,
    acceptance_rate_range = c(0, 1)
  ))
}

test_that("mh_chains retains independent fits and exposes joint diagnostics", {
  problem <- make_mh_chain_problem()
  starts <- matrix(
    c(-0.10, 0.05, 0, 0, 0.10, -0.05),
    nrow = 2L,
    dimnames = list(c("mu1", "mu2"), NULL)
  )
  fit <- mh_chains(
    problem,
    chains = 3L,
    initial_values = starts,
    seeds = c(101L, 202L, 303L),
    control = make_mh_chain_control()
  )

  expect_s4_class(fit, "ELresultMHChains")
  expect_identical(fit_status(fit), "completed")
  expect_identical(fit@seeds, c(101L, 202L, 303L))
  expect_identical(fit@diagnostics$rng_kind, unname(RNGkind()))
  expect_identical(
    unname(vapply(chain_results(fit), function(result) {
      result@diagnostics$rng$seed
    }, integer(1))),
    fit@seeds
  )
  expect_equal(fit@initial_values, starts, ignore_attr = TRUE)
  expect_true(all(fit@records$status == "completed"))
  expect_length(chain_results(fit), 3L)
  expect_true(all(vapply(
    chain_results(fit, successful = TRUE), is, logical(1), "ELresultMH"
  )))
  expect_length(parameter_draws(fit), 3L)
  expect_true(all(vapply(parameter_draws(fit), ncol, integer(1)) == 20L))
  expect_length(acceptance_rate(fit), 3L)

  report <- sampling_diagnostics(
    fit, rhat_threshold = 10, minimum_ess = 1,
    minimum_ess_fraction = 0
  )
  expect_s3_class(report, "HDELSamplingDiagnostics")
  expect_identical(report$requested_chain_count, 3L)
  expect_identical(report$completed_chain_count, 3L)
  expect_identical(report$diagnostic_chain_count, 3L)
  expect_identical(report$failed_chain_count, 0L)
  expect_identical(report$excluded_numerical_chain_count, 0L)
  expect_true(report$convergence_assessed)
  expect_true(all(is.finite(report$parameters$rhat)))
  expect_identical(report$parameters$parameter, c("mu1", "mu2"))
  expect_identical(
    rownames(parameter_draws(fit)[[1L]]), c("mu1", "mu2")
  )
  expect_s3_class(summary(fit, rhat_threshold = 10, minimum_ess = 1),
                  "summary.ELresultMHChains")
  diagnostic_calls <- 0L
  local_mocked_bindings(sampling_diagnostics = function(...) {
    diagnostic_calls <<- diagnostic_calls + 1L
    NULL
  }, .package = "HDEL")
  expect_match(paste(capture.output(show(fit)), collapse = "\n"),
               "Use sampling_diagnostics", fixed = TRUE)
  expect_identical(diagnostic_calls, 0L)
})

test_that("mh_chains preserves successful work after an R-level failure", {
  problem <- make_mh_chain_problem(guard = TRUE)
  starts <- cbind(c(0, 0), c(10, 0))
  fit <- mh_chains(
    problem,
    chains = 2L,
    initial_values = starts,
    seeds = c(11L, 22L),
    start_strategy = "user",
    control = make_mh_chain_control(20L, 10L)
  )

  expect_identical(fit_status(fit), "partial_failure")
  expect_s4_class(chain_results(fit)[[1L]], "ELresultMH")
  expect_null(chain_results(fit)[[2L]])
  expect_length(chain_results(fit, successful = TRUE), 1L)
  expect_match(fit@records$error[2L], "intentional invalid starting value")

  report <- sampling_diagnostics(fit, minimum_ess = 1)
  expect_identical(report$completed_chain_count, 1L)
  expect_identical(report$failed_chain_count, 1L)
  expect_identical(report$diagnostic_chain_count, 1L)
  expect_identical(report$computation_quality, "failed")
  expect_identical(report$overall_quality, "failed")
  expect_false(report$ready)
  expect_false(report$convergence_assessed)
})

test_that("an all-failed collection remains inspectable", {
  problem <- make_mh_chain_problem(guard = TRUE)
  fit <- mh_chains(
    problem,
    chains = 2L,
    initial_values = cbind(c(10, 0), c(11, 0)),
    seeds = c(23L, 24L),
    start_strategy = "user",
    control = make_mh_chain_control(20L, 10L)
  )
  expect_identical(fit_status(fit), "failed")
  expect_length(chain_results(fit, successful = TRUE), 0L)
  report <- sampling_diagnostics(fit, minimum_ess = 1)
  expect_identical(report$completed_chain_count, 0L)
  expect_identical(report$diagnostic_chain_count, 0L)
  expect_identical(report$failed_chain_count, 2L)
  expect_identical(report$overall_quality, "failed")
  expect_false(report$ready)
  expect_error(sampling_diagnostics(fit, minimum_ess = 0), "minimum_ess")
  expect_error(sampling_diagnostics(fit, max_lag = 1.5), "max_lag")
  expect_output(show(fit), "completed chains: 0")
})

test_that("numerically failed chains are retained but excluded from R-hat", {
  problem <- make_mh_chain_problem()
  fit <- mh_chains(
    problem, chains = 3L, seeds = c(31L, 32L, 33L),
    control = make_mh_chain_control()
  )
  fit@chains[[3L]]@diagnostics$quality <- "sampling-failed"
  fit@chains[[3L]]@diagnostics$sampling_usable <- FALSE
  fit@records$quality[3L] <- "sampling-failed"
  fit@records$usable[3L] <- FALSE

  report <- sampling_diagnostics(
    fit, rhat_threshold = 10, minimum_ess = 1,
    minimum_ess_fraction = 0
  )
  expect_identical(report$completed_chain_count, 3L)
  expect_identical(report$diagnostic_chain_count, 2L)
  expect_identical(report$excluded_numerical_chain_count, 1L)
  expect_identical(report$chain_count, 2L)
  expect_true(report$convergence_assessed)
  expect_identical(report$computation_quality, "failed")
  expect_identical(report$overall_quality, "failed")
  expect_false(report$ready)
})

test_that("mh_chains is reproducible and respects the caller RNG state", {
  problem <- make_mh_chain_problem()
  control <- make_mh_chain_control(16L, 8L)

  set.seed(12102)
  rng_before <- .Random.seed
  first <- mh_chains(
    problem, chains = 2L, seeds = c(1001L, 1002L), control = control
  )
  expect_identical(.Random.seed, rng_before)
  second <- mh_chains(
    problem, chains = 2L, seeds = c(1001L, 1002L), control = control
  )
  expect_identical(parameter_draws(first), parameter_draws(second))

  set.seed(12103)
  generated_first <- mh_chains(problem, chains = 2L, control = control)
  downstream_first <- stats::runif(1L)
  set.seed(12103)
  generated_second <- mh_chains(problem, chains = 2L, control = control)
  downstream_second <- stats::runif(1L)
  expect_identical(generated_first@seeds, generated_second@seeds)
  expect_identical(parameter_draws(generated_first),
                   parameter_draws(generated_second))
  expect_identical(downstream_first, downstream_second)
})

test_that("mh_chains applies one thinning contract to every chain", {
  problem <- make_mh_chain_problem()
  fit <- mh_chains(
    problem, chains = 2L, seeds = c(2101L, 2102L),
    control = SolverControl(sampling = list(
      mh_iterations = 20L, burn_in = 10L, mh_thinning = 2L,
      acceptance_rate_range = c(0, 1)
    ))
  )
  draws <- parameter_draws(fit)
  expect_true(all(vapply(draws, ncol, integer(1)) == 5L))
  expect_true(all(vapply(chain_results(fit, successful = TRUE), function(x) {
    identical(x@diagnostics$mh_thinning, 2L)
  }, logical(1))))
  report <- sampling_diagnostics(
    fit, rhat_threshold = 10, minimum_ess = 1,
    minimum_ess_fraction = 0
  )
  expect_identical(unname(report$draws_per_chain), c(5L, 5L))
})

test_that("mh_chains validates method, starts, seeds, and control", {
  problem <- make_mh_chain_problem()
  expect_error(mh_chains(problem, chains = 1L), "at least two")
  expect_error(
    mh_chains(problem, chains = 2L, initial_values = matrix(0, 3L, 2L)),
    "parameters in rows"
  )
  expect_error(
    mh_chains(problem, chains = 2L, seeds = c(1L, 1L)), "distinct"
  )
  expect_error(
    mh_chains(problem, chains = 2L,
              seeds = c(.Machine$integer.max + 1, 2)),
    "positive integer"
  )
  expect_error(mh_chains(problem, chains = 2L, control = list()),
               "SolverControl")

  non_mh <- ELproblem(
    problem@moment, theta0 = problem@theta0,
    method = "PG", tuning = 0.2, tau = 0.1
  )
  expect_error(mh_chains(non_mh, chains = 2L), "method = 'MH'")
})
