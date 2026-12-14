make_start_test_moment <- function() {
  x <- cbind(
    seq(-1, 1, length.out = 20) + 1.5,
    seq(-1, 1, length.out = 20) - 0.5,
    seq(-1, 1, length.out = 20) + 2.5,
    seq(-1, 1, length.out = 20) + 0.5
  )
  Moment(
    g = function(theta, x) {
      cbind(
        x[, 1L] - theta[1L], x[, 2L] - theta[2L],
        x[, 3L] - theta[1L], x[, 4L] - theta[2L]
      )
    },
    x = x
  )
}

test_that("ELproblem creates a named zero seed when its dimension is supplied", {
  moment <- make_start_test_moment()
  dimension_problem <- ELproblem(
    moment, parameter_dim = 2L, tuning = 0.1, tau = 0.05
  )
  named_problem <- ELproblem(
    moment, parameter_names = c("location1", "location2"),
    tuning = 0.1, tau = 0.05
  )

  expect_equal(dimension_problem@theta0, c(theta1 = 0, theta2 = 0))
  expect_identical(dimension_problem@theta0_source, "zero_default")
  expect_identical(dimension_problem@start_strategy, "auto")
  expect_identical(names(named_problem@theta0), c("location1", "location2"))
  expect_error(
    ELproblem(moment, tuning = 0.1, tau = 0.05),
    "theta0.*parameter_dim.*parameter_names"
  )
})

test_that("automatic preparation improves moment balance and user mode is exact", {
  problem <- ELproblem(
    make_start_test_moment(), parameter_dim = 2L,
    tuning = 0.1, tau = 0.05
  )
  automatic <- HDEL:::.prepare_problem_start(problem, problem@theta0)
  exact <- HDEL:::.prepare_problem_start(
    problem, c(theta1 = -3, theta2 = 4), strategy = "user"
  )

  expect_true(automatic$diagnostics$used)
  expect_false(automatic$diagnostics$timed_out)
  expect_equal(automatic$diagnostics$time_ceiling_seconds, 3)
  expect_lt(automatic$diagnostics$elapsed_seconds, 3)
  expect_gt(automatic$diagnostics$objective_calls, 0L)
  expect_gte(
    automatic$diagnostics$gradient_starts,
    automatic$diagnostics$completed_gradients
  )
  expect_lt(
    automatic$diagnostics$final_criterion,
    automatic$diagnostics$initial_criterion
  )
  expect_equal(automatic$value, c(theta1 = 2, theta2 = 0), tolerance = 1e-4)
  expect_equal(exact$value, c(theta1 = -3, theta2 = 4))
  expect_identical(exact$diagnostics$status, "user_start")
})

test_that("a supplied theta0 is exact by default, including an explicit zero", {
  moment <- make_start_test_moment()
  requested <- c(theta1 = -3, theta2 = 4)
  exact <- ELproblem(moment, theta0 = requested)
  zero <- ELproblem(moment, theta0 = numeric(2L))
  automatic <- ELproblem(moment, theta0 = requested, start_strategy = "auto")

  expect_identical(exact@start_strategy, "user")
  expect_identical(zero@start_strategy, "user")
  for (problem in list(exact, zero)) {
    start <- HDEL:::.prepare_problem_start(problem, problem@theta0)
    expect_identical(start$value, problem@theta0)
    expect_identical(start$diagnostics$objective_calls, 0L)
  }
  start <- HDEL:::.prepare_problem_start(automatic, automatic@theta0)
  expect_identical(start$diagnostics$seed, requested)
  expect_true(start$diagnostics$used)
  expect_lt(start$diagnostics$final_criterion, start$diagnostics$initial_criterion)
})

test_that("automatic preparation retains the seed when p is at least n", {
  x <- matrix(seq_len(12), nrow = 3L, ncol = 4L)
  moment <- Moment(
    g = function(theta, x) sweep(x, 2L, theta, "-"),
    x = x
  )
  problem <- ELproblem(
    moment, parameter_dim = 4L, tuning = 0.1, tau = 0.05
  )
  preparation <- HDEL:::.prepare_problem_start(
    problem, problem@theta0
  )

  expect_equal(preparation$value, problem@theta0)
  expect_false(preparation$diagnostics$used)
  expect_false(preparation$diagnostics$timed_out)
  expect_identical(
    preparation$diagnostics$status,
    "auto_skipped_high_dimensional_parameter"
  )
  expect_identical(preparation$diagnostics$sample_size, 3L)
  expect_identical(preparation$diagnostics$parameter_dimension, 4L)
  expect_identical(preparation$diagnostics$moment_dimension, 4L)
  expect_equal(preparation$diagnostics$elapsed_seconds, 0, tolerance = 0.1)
  expect_equal(preparation$diagnostics$objective_calls, 0L)
})

test_that("known-validity start preparation uses only declared valid moments", {
  x <- cbind(rep(2, 12), rep(100, 12))
  moment <- Moment(
    g = function(theta, x) cbind(
      x[, 1L] - theta[1L], x[, 2L] - theta[1L]
    ),
    x = x
  )
  specification <- Misspecification(
    xi_tuning = 0.05, lambda_tuning = 0.08,
    valid_moments = 1L, penalize_theta = FALSE
  )
  problem <- ELproblem(
    moment, parameter_dim = 1L, method = "MISSPEC",
    misspecification = specification
  )
  preparation <- HDEL:::.prepare_problem_start(problem, problem@theta0)

  expect_identical(preparation$diagnostics$moment_indices, 1L)
  expect_equal(unname(preparation$value), 2, tolerance = 1e-4)
})

test_that("sampling defaults are dispersed while explicit user starts remain exact", {
  problem <- ELproblem(
    make_start_test_moment(), parameter_dim = 2L,
    method = "MH", tuning = 0.1
  )
  automatic <- HDEL:::.sampling_start_plan(
    problem, 3L, NULL, c(101L, 102L, 103L), unit = "chain"
  )
  actual <- do.call(cbind, lapply(
    automatic$preparations, `[[`, "value"
  ))
  requested <- cbind(c(-1, 1), c(3, -2))
  exact <- HDEL:::.sampling_start_plan(
    problem, 2L, requested, c(201L, 202L), unit = "chain",
    start_strategy = "user"
  )

  expect_true(any(vapply(
    automatic$preparations,
    function(x) isTRUE(x$diagnostics$jittered), logical(1)
  )))
  expect_gt(nrow(unique(as.data.frame(t(actual)))), 1L)
  expect_equal(
    do.call(cbind, lapply(exact$preparations, `[[`, "value")),
    requested,
    ignore_attr = TRUE
  )
})

test_that("start controls and dimensions are validated", {
  moment <- make_start_test_moment()
  expect_error(
    ELproblem(moment, parameter_dim = 0), "positive integer"
  )
  expect_error(
    ELproblem(moment, parameter_dim = 2, parameter_names = "theta1"),
    "match"
  )
  expect_error(
    ELproblem(moment, parameter_dim = 2, start_strategy = "raw"),
    "should be one of"
  )
  expect_error(
    ELproblem(
      moment, parameter_dim = 2,
      start_control = list(jitter_scale = -1)
    ),
    "non-negative"
  )
  expect_error(
    ELproblem(
      moment, parameter_dim = 2,
      start_control = list(time_ceiling_seconds = 4)
    ),
    "Unknown start control"
  )
})

test_that("time-limited starts never return an incomplete gradient probe", {
  x <- matrix(rep(2, 20), ncol = 1L)
  moment <- Moment(
    g = function(theta, x) x - theta[1L],
    x = x
  )
  problem <- ELproblem(
    moment, parameter_dim = 1L, tuning = 0.1, tau = 0.05
  )
  fake_clock <- local({
    now <- -1
    function() {
      now <<- now + 1
      now
    }
  })

  preparation <- HDEL:::.prepare_problem_start(
    problem, problem@theta0,
    .time_ceiling_seconds = 7,
    .clock = fake_clock
  )

  expect_true(preparation$diagnostics$timed_out)
  expect_true(preparation$diagnostics$fallback)
  expect_identical(
    preparation$diagnostics$status, "auto_fallback_time_limit"
  )
  expect_equal(preparation$value, problem@theta0)
  expect_equal(preparation$diagnostics$completed_gradients, 0L)
  expect_gt(preparation$diagnostics$objective_calls, 0L)
})

test_that("time-limited starts retain the best complete stable candidate", {
  x <- matrix(rep(2, 20), ncol = 1L)
  reached_candidate <- FALSE
  moment <- Moment(
    g = function(theta, x) {
      if (abs(theta[1L] - 2) < .02) reached_candidate <<- TRUE
      x - theta[1L]
    },
    x = x
  )
  problem <- ELproblem(
    moment, parameter_dim = 1L, tuning = 0.1, tau = 0.05
  )
  fake_clock <- function() if (reached_candidate) 2 else 0

  preparation <- HDEL:::.prepare_problem_start(
    problem, problem@theta0,
    .time_ceiling_seconds = 1,
    .clock = fake_clock
  )

  expect_true(preparation$diagnostics$timed_out)
  expect_true(preparation$diagnostics$used)
  expect_false(preparation$diagnostics$fallback)
  expect_identical(
    preparation$diagnostics$status, "auto_balanced_time_limit"
  )
  expect_gt(preparation$diagnostics$completed_gradients, 0L)
  expect_lt(
    preparation$diagnostics$final_criterion,
    preparation$diagnostics$initial_criterion
  )
  expect_false(isTRUE(all.equal(preparation$value, problem@theta0)))
})

test_that("invalid automatic starts fall back without changing the seed", {
  moment <- Moment(
    g = function(theta, x) {
      stop("intentional invalid seed")
    },
    x = numeric(0)
  )
  problem <- ELproblem(
    moment, parameter_dim = 1L, tuning = 0.1, tau = 0.05
  )

  expect_warning(
    preparation <- HDEL:::.prepare_problem_start(
      problem, problem@theta0
    ),
    "could not evaluate"
  )

  expect_identical(
    preparation$diagnostics$status, "auto_fallback_invalid_seed"
  )
  expect_true(preparation$diagnostics$fallback)
  expect_false(preparation$diagnostics$timed_out)
  expect_equal(preparation$value, problem@theta0)
})

test_that("automatic sampling starts respect the parameter projection", {
  x <- matrix(rep(10, 20), ncol = 1L)
  problem <- ELproblem(
    Moment(g = function(theta, x) x - theta[1L], x = x),
    parameter_dim = 1L, method = "MH", tuning = 0.1,
    control = SolverControl(sampling = list(parameter_bound = 1))
  )

  preparation <- HDEL:::.prepare_problem_start(
    problem, problem@theta0
  )

  expect_true(preparation$diagnostics$used)
  expect_lte(abs(preparation$value), 1)
  expect_lt(
    preparation$diagnostics$final_criterion,
    preparation$diagnostics$initial_criterion
  )
})
