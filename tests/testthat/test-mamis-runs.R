make_mamis_runs_problem <- function(guard = FALSE) {
  set.seed(12201)
  n <- 24L
  x <- matrix(stats::rnorm(n * 6L), nrow = n)
  moment <- Moment(
    g = function(theta, x) {
      if (guard && theta[2L] > 50) {
        stop("intentional invalid MAMIS starting region")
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
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MAMIS", tuning = 0.2, parameter_bound = NULL
  )
}

make_mamis_runs_control <- function(parameter_bound = 5) {
  SolverControl(
    sampling = list(
      mamis_iterations = 2L,
      initial_batch_size = 5L,
      batch_increment = 2L,
      parameter_bound = parameter_bound,
      minimum_ess_fraction = 0,
      maximum_inner_failure_fraction = 1
    )
  )
}

test_that("mamis_runs retains fits and exposes cross-run diagnostics", {
  problem <- make_mamis_runs_problem()
  starts <- matrix(
    c(-0.10, 0.05, 0, 0, 0.10, -0.05),
    nrow = 2L,
    dimnames = list(c("mu1", "mu2"), NULL)
  )
  fit <- mamis_runs(
    problem,
    runs = 3L,
    initial_values = starts,
    seeds = c(101L, 202L, 303L),
    control = make_mamis_runs_control()
  )

  expect_s4_class(fit, "ELresultMAMISRuns")
  expect_identical(fit_status(fit), "completed")
  expect_identical(fit@seeds, c(101L, 202L, 303L))
  expect_identical(fit@diagnostics$rng_kind, unname(RNGkind()))
  expect_identical(
    unname(vapply(run_results(fit), function(result) {
      result@diagnostics$rng$seed
    }, integer(1))),
    fit@seeds
  )
  expect_equal(fit@initial_values, starts, ignore_attr = TRUE)
  expect_length(run_results(fit), 3L)
  expect_true(all(vapply(
    run_results(fit, successful = TRUE), is, logical(1), "ELresultMAMIS"
  )))
  expect_length(parameter_draws(fit), 3L)
  expect_length(importance_weights(fit), 3L)
  expect_length(importance_weights(fit, log = TRUE), 3L)
  expect_true(all(vapply(
    Map(
      function(log_weight, weight) {
        isTRUE(all.equal(exp(log_weight), weight, tolerance = 1e-15))
      },
      importance_weights(fit, log = TRUE),
      importance_weights(fit)
    ),
    identity, logical(1)
  )))
  expect_length(effective_sample_size(fit), 3L)
  expect_length(proposal_history(fit), 3L)

  report <- sampling_diagnostics(fit, minimum_ess_fraction = 0)
  expect_s3_class(report, "HDELSamplingDiagnostics")
  expect_identical(report$method, "MAMIS-runs")
  expect_identical(report$requested_run_count, 3L)
  expect_identical(report$completed_run_count, 3L)
  expect_identical(report$diagnostic_run_count, 3L)
  expect_identical(report$failed_run_count, 0L)
  expect_identical(report$dispersion_role, "descriptive")
  expect_identical(report$parameters$parameter, c("mu1", "mu2"))
  expect_true(all(report$parameters$run_count == 3L))
  expect_equal(nrow(report$weights), 3L)
  expect_true(all(is.finite(report$weights$ess_fraction)))
  expect_s3_class(
    summary(fit, minimum_ess_fraction = 0),
    "summary.ELresultMAMISRuns"
  )
  diagnostic_calls <- 0L
  local_mocked_bindings(
    sampling_diagnostics = function(...) {
      diagnostic_calls <<- diagnostic_calls + 1L
      NULL
    },
    effective_sample_size = function(...) {
      diagnostic_calls <<- diagnostic_calls + 1L
      1
    },
    .package = "HDEL"
  )
  expect_match(paste(capture.output(show(fit)), collapse = "\n"),
               "Use sampling_diagnostics", fixed = TRUE)
  expect_match(paste(capture.output(show(run_results(fit)[[1L]])), collapse = "\n"),
               "Stored importance draws", fixed = TRUE)
  expect_identical(diagnostic_calls, 0L)
})

test_that("mamis_runs preserves partial and complete R-level failures", {
  problem <- make_mamis_runs_problem(guard = TRUE)
  control <- make_mamis_runs_control(parameter_bound = 200)
  partial <- mamis_runs(
    problem,
    runs = 2L,
    initial_values = cbind(c(0, 0), c(0, 100)),
    seeds = c(11L, 22L),
    start_strategy = "user",
    control = control
  )
  expect_identical(fit_status(partial), "partial_failure")
  expect_s4_class(run_results(partial)[[1L]], "ELresultMAMIS")
  expect_null(run_results(partial)[[2L]])
  expect_match(partial@records$error[2L], "intentional invalid")
  partial_report <- sampling_diagnostics(
    partial, minimum_ess_fraction = 0
  )
  expect_identical(partial_report$completed_run_count, 1L)
  expect_identical(partial_report$failed_run_count, 1L)
  expect_identical(partial_report$computation_quality, "failed")
  expect_false(partial_report$ready)

  failed <- mamis_runs(
    problem,
    runs = 2L,
    initial_values = cbind(c(0, 100), c(0, 110)),
    seeds = c(23L, 24L),
    start_strategy = "user",
    control = control
  )
  expect_identical(fit_status(failed), "failed")
  expect_length(run_results(failed, successful = TRUE), 0L)
  failed_report <- sampling_diagnostics(failed, minimum_ess_fraction = 0)
  expect_identical(failed_report$diagnostic_run_count, 0L)
  expect_identical(failed_report$overall_quality, "failed")
  expect_false(failed_report$ready)
  expect_output(show(failed), "completed runs: 0")
})

test_that("numerically failed MAMIS runs are retained but excluded", {
  fit <- mamis_runs(
    make_mamis_runs_problem(), runs = 3L,
    seeds = c(31L, 32L, 33L), control = make_mamis_runs_control()
  )
  fit@runs[[3L]]@diagnostics$quality <- "sampling-failed"
  fit@runs[[3L]]@diagnostics$sampling_usable <- FALSE
  fit@records$quality[3L] <- "sampling-failed"
  fit@records$usable[3L] <- FALSE

  report <- sampling_diagnostics(fit, minimum_ess_fraction = 0)
  expect_identical(report$completed_run_count, 3L)
  expect_identical(report$diagnostic_run_count, 2L)
  expect_identical(report$excluded_numerical_run_count, 1L)
  expect_identical(report$computation_quality, "failed")
  expect_identical(report$overall_quality, "failed")
  expect_false(report$ready)
})

test_that("mamis_runs is reproducible and respects the caller RNG state", {
  problem <- make_mamis_runs_problem()
  control <- make_mamis_runs_control()

  set.seed(12202)
  rng_before <- .Random.seed
  first <- mamis_runs(
    problem, runs = 2L, seeds = c(1001L, 1002L), control = control
  )
  expect_identical(.Random.seed, rng_before)
  second <- mamis_runs(
    problem, runs = 2L, seeds = c(1001L, 1002L), control = control
  )
  expect_identical(parameter_draws(first), parameter_draws(second))
  expect_identical(importance_weights(first), importance_weights(second))

  set.seed(12203)
  generated_first <- mamis_runs(problem, runs = 2L, control = control)
  downstream_first <- stats::runif(1L)
  set.seed(12203)
  generated_second <- mamis_runs(problem, runs = 2L, control = control)
  downstream_second <- stats::runif(1L)
  expect_identical(generated_first@seeds, generated_second@seeds)
  expect_identical(parameter_draws(generated_first),
                   parameter_draws(generated_second))
  expect_identical(downstream_first, downstream_second)
})

test_that("mamis_runs validates method, starts, seeds, and control", {
  problem <- make_mamis_runs_problem()
  expect_error(mamis_runs(problem, runs = 1L), "at least two")
  expect_error(
    mamis_runs(problem, runs = 2L, initial_values = matrix(0, 3L, 2L)),
    "parameters in rows"
  )
  expect_error(
    mamis_runs(problem, runs = 2L, seeds = c(1L, 1L)), "distinct"
  )
  expect_error(
    mamis_runs(problem, runs = 2L,
               seeds = c(.Machine$integer.max + 1, 2)),
    "positive integer"
  )
  expect_error(mamis_runs(problem, runs = 2L, control = list()),
               "SolverControl")
  expect_error(sampling_diagnostics(
    new("ELresultMAMISRuns"), minimum_ess_fraction = 2
  ), "minimum_ess_fraction")

  non_mamis <- ELproblem(
    problem@moment, theta0 = problem@theta0,
    method = "MH", tuning = 0.2
  )
  expect_error(mamis_runs(non_mamis, runs = 2L), "method = 'MAMIS'")
})
