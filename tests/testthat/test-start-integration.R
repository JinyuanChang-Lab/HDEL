make_start_integration_problem <- function(method = "PG",
                                           validity = "none") {
  set.seed(12004)
  n <- 24L
  x <- matrix(stats::rnorm(n * 6L), nrow = n)
  moment <- Moment(
    g = function(theta, x) {
      cbind(
        x[, 1L] - theta[1L], x[, 2L] - theta[2L],
        x[, 3L] - theta[1L], x[, 4L] - theta[2L],
        x[, 5L] - theta[1L], x[, 6L] - theta[2L]
      )
    },
    x = x
  )
  outer_control <- if (identical(validity, "unknown")) {
    list(
      max_iterations = 1000L,
      max_inner_evaluations = 10000L,
      initial_step = 0.01,
      parameter_tolerance = 1e-4,
      objective_tolerance = 1e-6,
      stationarity_abs_tolerance = 1e-4,
      stationarity_rel_tolerance = 1e-3
    )
  } else {
    list(
      max_iterations = 20L,
      max_inner_evaluations = 1000L,
      initial_step = 0.01
    )
  }
  control <- SolverControl(
    outer = outer_control,
    sampling = list(
      mh_iterations = 12L,
      burn_in = 6L,
      acceptance_rate_range = c(0, 1),
      mamis_iterations = 2L,
      initial_batch_size = 5L,
      batch_increment = 2L,
      minimum_ess_fraction = 0,
      maximum_inner_failure_fraction = 1
    )
  )
  misspecification <- switch(
    validity,
    none = NULL,
    known = Misspecification(
      "known_valid_moments", pi = 0.05, nu = 0.08,
      valid_moments = 1:2, penalize_theta = FALSE
    ),
    unknown = Misspecification(
      "unknown_moment_validity", pi = 0.04, nu = 0.07,
      tau = 0.1, penalize_theta = FALSE, adaptive_floor = 1e-8
    )
  )
  ELproblem(
    moment, parameter_dim = 2L, method = method,
    tuning = 0.1, tau = 0.05,
    misspecification = misspecification, control = control
  )
}

count_start_preparations <- function(code) {
  calls <- 0L
  original <- HDEL:::.prepare_problem_start
  value <- testthat::with_mocked_bindings(
    force(code),
    .prepare_problem_start = function(...) {
      calls <<- calls + 1L
      original(...)
    },
    .package = "HDEL"
  )
  list(value = value, calls = calls)
}

test_that("one-stage tuning prepares and reuses exactly one start", {
  problem <- make_start_integration_problem("PG")
  counted <- count_start_preparations(tune(
    problem,
    TuningGrid(
      "custom", xi_tuning = c(0.04, 0.06), lambda_tuning = 0.1
    ),
    eligibility = "finite"
  ))

  expect_identical(counted$calls, 1L)
  expect_s4_class(counted$value, "ELTuningResult")
  starts <- lapply(counted$value@fits, function(fit) fit@diagnostics$start)
  expect_true(all(vapply(starts, is.list, logical(1))))
  expect_true(all(vapply(
    starts,
    function(start) identical(start$time_ceiling_seconds, 3),
    logical(1)
  )))
  expect_true(all(vapply(
    starts[-1L], identical, logical(1), starts[[1L]]
  )))
})

test_that("misspecification profiles prepare the structural start once", {
  known <- count_start_preparations(psolve(
    make_start_integration_problem("MISSPEC", "known")
  ))
  expect_identical(known$calls, 1L)
  expect_identical(known$value@diagnostics$statistical_stages, 1L)
  expect_identical(
    known$value@diagnostics$start$time_ceiling_seconds, 3
  )

  unknown <- suppressWarnings(count_start_preparations(psolve(
      make_start_integration_problem("MISSPEC", "unknown"),
      stage_transition = "approximate"
    )))
  expect_identical(unknown$calls, 1L)
  expect_identical(unknown$value@diagnostics$statistical_stages, 2L)
  expect_identical(
    unknown$value@diagnostics$statistical_completion, "two-stage"
  )
  expect_identical(
    unknown$value@diagnostics$start$time_ceiling_seconds, 3
  )
})

test_that("default MH chains share one prepared centre", {
  problem <- make_start_integration_problem("MH")
  counted <- count_start_preparations(mh_chains(
    problem, chains = 3L, seeds = c(101L, 202L, 303L)
  ))

  expect_identical(counted$calls, 1L)
  expect_s4_class(counted$value, "ELresultMHChains")
  starts <- counted$value@diagnostics$starts
  expect_length(starts, 3L)
  expect_true(all(vapply(
    starts,
    function(start) identical(start$time_ceiling_seconds, 3),
    logical(1)
  )))
  expect_true(all(vapply(
    chain_results(counted$value, successful = TRUE),
    function(fit) is.list(fit@diagnostics$start), logical(1)
  )))
})

test_that("default MAMIS runs share one prepared centre", {
  problem <- make_start_integration_problem("MAMIS")
  counted <- count_start_preparations(mamis_runs(
    problem, runs = 3L, seeds = c(401L, 402L, 403L)
  ))

  expect_identical(counted$calls, 1L)
  expect_s4_class(counted$value, "ELresultMAMISRuns")
  starts <- counted$value@diagnostics$starts
  expect_length(starts, 3L)
  expect_true(all(vapply(
    starts,
    function(start) identical(start$time_ceiling_seconds, 3),
    logical(1)
  )))
  expect_true(all(vapply(
    run_results(counted$value, successful = TRUE),
    function(fit) is.list(fit@diagnostics$start), logical(1)
  )))
})

test_that("a psolve theta0 override bypasses automatic preparation by default", {
  problem <- make_start_integration_problem("PG")
  requested <- c(theta1 = -0.25, theta2 = 0.50)
  fit <- psolve(
    problem, theta0 = requested,
    control = SolverControl(outer = list(
      max_iterations = 1L, max_inner_evaluations = 20L
    ))
  )
  start <- fit@diagnostics$start

  expect_identical(start$status, "user_start")
  expect_identical(start$objective_calls, 0L)
  expect_identical(start$gradient_starts, 0L)
  expect_false(start$timed_out)
  expect_true(is.na(start$time_ceiling_seconds))
  expect_equal(start$actual, requested, ignore_attr = TRUE)
  auto <- psolve(problem, theta0 = requested, start_strategy = "auto")
  expect_identical(auto@diagnostics$start$requested_strategy, "auto")
  expect_identical(auto@diagnostics$start$seed, requested)
})

test_that("tune uses the supplied start stored in its problem", {
  template <- make_start_integration_problem("PG")
  requested <- c(theta1 = -0.25, theta2 = 0.50)
  problem <- ELproblem(template@moment, theta0 = requested,
    tuning = 0.1, tau = 0.05, control = template@control)
  result <- tune(problem,
    TuningGrid("custom", xi_tuning = c(0.04, 0.06), lambda_tuning = 0.1),
    eligibility = "finite")
  for (fit in result@fits) {
    expect_identical(diagnostics(fit)$start$actual, requested)
    expect_identical(diagnostics(fit)$start$objective_calls, 0L)
  }
})

test_that("a sampling theta0 override uses the exact start without another option", {
  requested <- c(theta1 = -0.25, theta2 = 0.50)
  for (method in c("MH", "MAMIS")) {
    fit <- psolve(make_start_integration_problem(method), theta0 = requested, seed = 3L)
    expect_identical(diagnostics(fit)$start$actual, requested)
    expect_identical(diagnostics(fit)$start$objective_calls, 0L)
  }
})
