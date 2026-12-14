scad_penalty_test <- function(x, tau, a = 3.7) {
  absolute <- abs(x)
  ifelse(
    absolute <= tau,
    tau * absolute,
    ifelse(
      absolute <= a * tau,
      (2 * a * tau * absolute - absolute^2 - tau^2) /
        (2 * (a - 1)),
      tau^2 * (a + 1) / 2
    )
  )
}

scad_numeric_minimum <- function(z, tau, scale, a = 3.7) {
  objective <- function(x) {
    0.5 * (x - z)^2 + scale * scad_penalty_test(x, tau, a)
  }
  limit <- max(abs(z) + scale * tau + 1, a * tau + 1)
  boundaries <- sort(unique(c(-limit, -a * tau, -tau, 0,
                              tau, a * tau, limit)))
  candidates <- boundaries
  for (j in seq_len(length(boundaries) - 1L)) {
    candidates <- c(candidates, stats::optimize(
      objective, boundaries[j:(j + 1L)], tol = 1e-12
    )$minimum)
  }
  values <- vapply(candidates, objective, numeric(1))
  list(point = candidates[which.min(values)], value = min(values))
}

test_that("L1 proximal map is exact", {
  expect_equal(HDEL:::l1_prox_test_bridge(3, 1), 2)
  expect_equal(HDEL:::l1_prox_test_bridge(-0.5, 1), 0)
  expect_equal(HDEL:::l1_prox_test_bridge(-3, 1), -2)
})

test_that("SCAD proximal map attains the scalar global minimum", {
  tau <- 0.2
  grid <- expand.grid(
    z = c(-2, -0.5, -0.1, 0, 0.1, 0.5, 2),
    scale = c(0.01, 0.25, 1, 5)
  )
  for (i in seq_len(nrow(grid))) {
    z <- grid$z[i]
    scale <- grid$scale[i]
    candidate <- HDEL:::scad_prox_test_bridge(z, tau, scale)
    numerical <- scad_numeric_minimum(z, tau, scale)
    candidate_value <- 0.5 * (candidate - z)^2 +
      scale * scad_penalty_test(candidate, tau)
    expect_lte(candidate_value - numerical$value, 1e-8)
  }
})

test_that("coordinate-metric proximal maps use the matching step", {
  point <- c(2, -1, 0.25)
  steps <- c(0.1, 0.2, 0.4)
  weights <- c(1, 2, 0)
  tuning <- 0.5
  n <- 3

  l1 <- HDEL:::vector_prox_test_bridge(
    point, steps, tuning, weights, "L1", n
  )
  threshold <- n * steps * weights * tuning
  expect_equal(drop(l1), sign(point) * pmax(abs(point) - threshold, 0))

  scad <- HDEL:::vector_prox_test_bridge(
    point, steps, tuning, weights, "SCAD", n
  )
  scalar <- vapply(seq_along(point), function(j) {
    if (weights[j] == 0) return(point[j])
    HDEL:::scad_prox_test_bridge(
      point[j], tuning, n * steps[j] * weights[j]
    )
  }, numeric(1))
  expect_equal(drop(scad), scalar)
  expect_error(
    HDEL:::vector_prox_test_bridge(
      point, c(0.1, -0.2, 0.3), tuning, weights, "SCAD", n
    ),
    "positive and finite"
  )
})

test_that("bounded-normalized acceleration is followed by PG diagnostics", {
  set.seed(12001)
  x <- matrix(stats::rnorm(60), nrow = 20, ncol = 3)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")
  fit <- HDEL:::beta_solver(
    beta0 = colMeans(x),
    g_fun = moment_fun,
    nu = 0.2,
    tau = 0.01,
    opt_list = list(
      max_iter = 2L,
      pg_accelerator = "bounded_normalized",
      pg_accelerator_max_iter = 2L,
      pg_accelerator_learning_rate = 0.001,
      pg_accelerator_clip = 2,
      pg_max_inner_calls = 50L,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG",
    verbose = FALSE
  )

  expect_identical(fit$diagnostics$accelerator, "bounded_normalized")
  expect_lte(fit$diagnostics$accelerator_iterations, 2L)
  expect_gte(fit$diagnostics$stationarity_correction_iterations, 0L)
  if (fit$diagnostics$accelerator_iterations > 0L) {
    expect_gte(fit$diagnostics$accelerator_step_min, 0.0005)
    expect_lte(fit$diagnostics$accelerator_step_max, 0.002)
  }
  expect_true(isTRUE(fit$diagnostics$full_stationarity_assessed))
})

test_that("frozen bounded metric is used consistently during correction", {
  set.seed(12001)
  x <- matrix(stats::rnorm(60), nrow = 20, ncol = 3)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")
  fit <- HDEL:::beta_solver(
    beta0 = colMeans(x),
    g_fun = moment_fun,
    nu = 0.2,
    tau = 0.01,
    opt_list = list(
      max_iter = 2L,
      pg_accelerator = "bounded_normalized",
      pg_accelerator_max_iter = 2L,
      pg_accelerator_learning_rate = 0.001,
      pg_accelerator_clip = 2,
      pg_correction_metric = "frozen_accelerator",
      pg_max_inner_calls = 50L,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG",
    verbose = FALSE
  )

  expect_identical(fit$diagnostics$correction_metric, "frozen_accelerator")
  if (fit$diagnostics$accelerator_iterations > 0L) {
    expect_identical(
      fit$diagnostics$correction_metric_status,
      "frozen_from_accelerator"
    )
    expect_gte(fit$diagnostics$correction_metric_min, 0.5)
    expect_lte(fit$diagnostics$correction_metric_max, 2)
  }
  correction_trace <- fit$diagnostics$outer_trace
  expect_true(all(diff(correction_trace$objective) <= 1e-8))
})

test_that("controlled step reuse reports bounded growth attempts", {
  set.seed(12002)
  x <- matrix(stats::rnorm(60), nrow = 20, ncol = 3)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")
  fit <- HDEL:::beta_solver(
    beta0 = colMeans(x),
    g_fun = moment_fun,
    nu = 0.2,
    tau = 0.01,
    opt_list = list(
      max_iter = 8L,
      pg_step_initialization = "controlled",
      pg_step_growth_interval = 2L,
      pg_initial_step = 0.001,
      pg_max_inner_calls = 80L,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG",
    verbose = FALSE
  )

  expect_identical(fit$diagnostics$step_initialization, "controlled")
  expect_identical(fit$diagnostics$step_growth_interval, 2L)
  expect_gte(fit$diagnostics$controlled_growth_attempts, 0L)
  expect_gte(fit$diagnostics$controlled_growth_acceptances, 0L)
  expect_lte(
    fit$diagnostics$controlled_growth_acceptances,
    fit$diagnostics$controlled_growth_attempts
  )
})

test_that("safeguarded reuse exposes refresh and fallback diagnostics", {
  set.seed(12006)
  x <- matrix(stats::rnorm(60), nrow = 20, ncol = 3)
  moment_fun <- function(theta) sweep(x, 2L, theta, "-")
  fit <- HDEL:::beta_solver(
    beta0 = rep(2, 3L),
    g_fun = moment_fun,
    nu = 0.2,
    tau = 0.01,
    opt_list = list(
      max_iter = 8L,
      pg_step_initialization = "safeguarded",
      pg_step_growth_interval = 2L,
      pg_safeguard_refresh_interval = 1L,
      pg_safeguard_improvement_tol = 0.999,
      pg_initial_step = 1,
      pg_max_inner_calls = 300L,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG",
    verbose = FALSE
  )

  expect_identical(fit$diagnostics$step_initialization, "safeguarded")
  expect_identical(fit$diagnostics$safeguard_refresh_interval, 1L)
  expect_equal(fit$diagnostics$safeguard_improvement_tolerance, 0.999)
  expect_gte(fit$diagnostics$safeguard_refresh_attempts, 1L)
  expect_gte(fit$diagnostics$safeguard_refresh_acceptances, 1L)
  expect_lte(
    fit$diagnostics$safeguard_refresh_acceptances,
    fit$diagnostics$safeguard_refresh_attempts
  )
  expect_gte(fit$diagnostics$safeguard_failure_retries, 0L)
  expect_gte(fit$diagnostics$safeguard_failure_recoveries, 0L)
  expect_lte(
    fit$diagnostics$safeguard_failure_recoveries,
    fit$diagnostics$safeguard_failure_retries
  )
  expect_true(is.character(fit$diagnostics$line_search_terminal_reason))
  expect_length(fit$diagnostics$line_search_terminal_reason, 1L)
})

test_that("deterministic PG accepts only decreasing high-dimensional updates", {
  set.seed(2401)
  n <- 8L
  p <- 12L
  truth <- c(1, -0.75, rep(0, p - 2L))
  x <- matrix(stats::rnorm(n * p), nrow = n)
  x <- sweep(x, 2L, truth, "+")
  moment_fun <- function(theta) sweep(x, 2L, as.numeric(theta), "-")

  fit <- HDEL:::beta_solver(
    beta0 = colMeans(x),
    g_fun = moment_fun,
    nu = 0.3,
    tau = 0.02,
    opt_list = list(
      max_iter = 3L,
      target_gap = 1e-7,
      MAX_NT_ITER = 800L,
      pg_initial_step = 1e-3,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG",
    verbose = FALSE
  )

  expect_identical(fit$method, "PG")
  expect_true(n < length(fit$theta))
  expect_true(n < length(fit$lambda))
  expect_true(all(is.finite(fit$theta)))
  expect_true(all(is.finite(fit$lambda)))
  expect_gte(fit$niter, 1L)
  expect_gte(length(fit$val_iter), 2L)
  expect_true(all(diff(fit$val_iter) <= 1e-8))
  expect_true(isTRUE(fit$diagnostics$inner_kkt_passed))
  expect_true(isTRUE(fit$diagnostics$full_stationarity_assessed))
  expect_identical(fit$diagnostics$sample_size, n)
  expect_identical(fit$diagnostics$parameter_dimension, p)
  expect_identical(fit$diagnostics$moment_dimension, p)
  expect_named(fit$diagnostics, c(
    "status", "converged", "inner_solver_converged",
    "inner_kkt_passed", "inner_raw_kkt_passed",
    "inner_scale_invariant_kkt_passed", "inner_domain_valid",
    "inner_kkt_residual", "inner_kkt_threshold",
    "inner_scale_invariant_kkt_residual",
    "inner_scale_invariant_kkt_threshold",
    "inner_active_residual", "inner_inactive_residual",
    "inner_status", "inner_core_status", "inner_route_stage",
    "inner_route_attempts", "inner_fallback_used",
    "inner_warm_start_uses", "inner_unbounded",
    "inner_boundedness_checked", "inner_boundedness_margin",
    "multiplier_penalty", "multiplier_solver",
    "resolved_multiplier_weights", "outer_penalty_weights",
    "inner_majorization_iterations", "inner_majorization_converged",
    "inner_work_limit_reached",
    "inner_majorization_monotone",
    "inner_majorization_parameter_change",
    "inner_majorization_objective_change",
    "inner_majorization_objective_path",
    "inner_zero_cleanup_attempted", "inner_zero_cleanup_accepted",
    "inner_zero_cleanup_count", "inner_zero_cleanup_max_abs",
    "inner_zero_cleanup_objective_change",
    "inner_active_polish_attempted", "inner_active_polish_accepted",
    "inner_active_polish_converged", "inner_active_polish_iterations",
    "inner_active_polish_initial_residual",
    "inner_active_polish_final_residual",
    "inner_active_polish_objective_change", "inner_active_polish_status",
    "outer_stationarity_passed", "full_stationarity_assessed",
    "outer_stationarity_residual",
    "outer_stationarity_threshold", "outer_active_residual",
    "outer_inactive_residual", "outer_proximal_mapping_residual",
    "outer_diagnostic_step", "relative_parameter_change",
    "relative_objective_change", "parameter_projection_residual",
    "parameter_space", "accepted_step", "line_search_evaluations",
    "inner_calls", "inner_failures", "inner_solver_status_failures",
    "inner_unbounded_failures", "inner_work_limit_failures",
    "objective_rejections", "inner_call_limit_reached",
    "sample_size", "parameter_dimension", "moment_dimension",
    "profile_contract_version", "profile_name", "profile_stage",
    "outer_penalty", "profile", "accelerator", "accelerator_status",
    "accelerator_iterations", "accelerator_failures",
    "accelerator_step_min", "accelerator_step_max",
    "stationarity_correction_iterations", "outer_trace_interval",
    "step_initialization", "step_growth_interval",
    "controlled_growth_attempts", "controlled_growth_acceptances",
    "safeguard_refresh_interval", "safeguard_improvement_tolerance",
    "safeguard_refresh_attempts", "safeguard_refresh_acceptances",
    "safeguard_failure_retries", "safeguard_failure_recoveries",
    "line_search_nonfinite_candidates", "line_search_terminal_reason",
    "correction_metric",
    "correction_metric_status", "correction_metric_min",
    "correction_metric_max", "accepted_coordinate_step_min",
    "accepted_coordinate_step_max", "outer_trace"
  ))
  expect_s3_class(fit$diagnostics$outer_trace, "data.frame")
  expect_named(fit$diagnostics$outer_trace, c(
    "iteration", "phase", "objective", "stationarity_residual",
    "stationarity_threshold", "accepted_step", "backtracks",
    "inner_calls", "line_search_evaluations", "objective_rejections",
    "relative_parameter_change", "relative_objective_change"
  ))
  expect_identical(fit$diagnostics$outer_trace_interval, 10L)
  expect_identical(fit$diagnostics$step_initialization, "reset")
  expect_identical(fit$diagnostics$step_growth_interval, 5L)
  expect_identical(fit$diagnostics$controlled_growth_attempts, 0L)
  expect_identical(fit$diagnostics$controlled_growth_acceptances, 0L)
  expect_identical(fit$diagnostics$safeguard_refresh_attempts, 0L)
  expect_identical(fit$diagnostics$safeguard_failure_retries, 0L)
  expect_identical(fit$diagnostics$line_search_terminal_reason,
                   "not_applicable")
  expect_identical(fit$diagnostics$correction_metric, "identity")
  expect_identical(fit$diagnostics$correction_metric_status, "identity")
  expect_equal(fit$diagnostics$correction_metric_min, 1)
  expect_equal(fit$diagnostics$correction_metric_max, 1)
  expect_identical(tail(fit$diagnostics$outer_trace$phase, 1L), "terminal")
  expect_equal(
    tail(fit$diagnostics$outer_trace$stationarity_residual, 1L),
    fit$diagnostics$outer_stationarity_residual
  )
  result <- HDEL:::make_ELresult(fit)
  expect_s4_class(result, "ELresultOPTIM")
  expect_identical(result@method, "PG")
  expect_identical(result@status, fit$status)
  expect_identical(result@converged, fit$converged)
  expect_identical(result@diagnostics$status, fit$status)
})

test_that("PG satisfies sufficient decrease and reports its iteration limit", {
  set.seed(2401)
  n <- 8L
  p <- 12L
  truth <- c(1, -0.75, rep(0, p - 2L))
  x <- matrix(stats::rnorm(n * p), nrow = n)
  x <- sweep(x, 2L, truth, "+")
  initial <- colMeans(x)
  opt <- list(
    max_iter = 3L,
    target_gap = 1e-7,
    MAX_NT_ITER = 800L,
    pg_initial_step = 1e-3,
    pg_inner_kkt_abs_tol = 1e-3,
    pg_inner_kkt_rel_tol = 1e-2,
    pg_sufficient_decrease = 1e-4,
    pg_trace_interval = 1L
  )
  for (rows in list(seq_len(n), rev(seq_len(n)))) {
    moment_fun <- function(theta) sweep(x[rows, , drop = FALSE], 2L,
                                       as.numeric(theta), "-")
    fit <- HDEL:::beta_solver(
      beta0 = initial, g_fun = moment_fun, nu = 0.3, tau = 0.02,
      opt_list = opt, method = "PG", verbose = FALSE
    )

    objective <- drop(fit$val_iter)
    theta <- fit$theta_iter
    trace <- fit$diagnostics$outer_trace
    step <- trace$accepted_step[trace$iteration > 0L]
    delta <- theta[, -1L, drop = FALSE] - theta[, -ncol(theta), drop = FALSE]
    required <- 0.5 * opt$pg_sufficient_decrease * colSums(delta^2) / step

    expect_length(objective, 4L)
    expect_length(step, 3L)
    expect_true(all(is.finite(step) & step > 0))
    expect_true(all(is.finite(objective)))
    expect_true(all(required > 0 & -diff(objective) >= required))
    expect_identical(fit$niter, 3)
    expect_identical(fit$status, "max_iterations")
    expect_false(fit$converged)
    expect_true(fit$diagnostics$inner_kkt_passed)
    expect_gt(fit$diagnostics$outer_stationarity_residual,
              fit$diagnostics$outer_stationarity_threshold)
    expect_identical(fit$diagnostics$profile_name, "correct_specification")
    expect_identical(fit$diagnostics$profile_stage, "estimation")
    expect_identical(fit$diagnostics$outer_penalty, "SCAD")
    expect_identical(fit$diagnostics$multiplier_penalty, "L1")
    expect_true(isTRUE(fit$diagnostics$profile$backend_active))
  }
})

test_that("SCAD multiplier majorization reaches the SCAD KKT conditions", {
  set.seed(2808)
  moments <- cbind(
    stats::rnorm(60, 0.4, 1),
    stats::rnorm(60, -0.25, 0.8),
    stats::rnorm(60, 0.05, 1.2)
  )
  nu <- 0.08
  shape <- 3.7
  fit <- HDEL:::scad_multiplier_test_bridge(
    moments, nu, shape,
    list(
      target_gap = 1e-7,
      MAX_NT_ITER = 1000L,
      pg_inner_kkt_abs_tol = 1e-6,
      pg_inner_kkt_rel_tol = 1e-5,
      scad_lla_param_tol = 1e-7,
      scad_lla_objective_tol = 1e-9
    )
  )

  derivative_magnitude <- function(value) {
    absolute <- abs(value)
    ifelse(
      absolute <= nu,
      nu,
      ifelse(
        absolute <= shape * nu,
        pmax(shape * nu - absolute, 0) / (shape - 1),
        0
      )
    )
  }
  predictor <- drop(1 + moments %*% fit$lambda)
  score <- colMeans(moments / predictor)
  active <- abs(fit$lambda) > 1e-6
  residual <- numeric(length(fit$lambda))
  residual[active] <- abs(
    score[active] - derivative_magnitude(fit$lambda[active]) *
      sign(fit$lambda[active])
  )
  residual[!active] <- pmax(abs(score[!active]) - nu, 0)

  expect_true(fit$converged)
  expect_identical(fit$status, "scad_lla_converged")
  expect_true(fit$majorization_converged)
  expect_true(fit$majorization_monotone)
  expect_gte(fit$majorization_iterations, 2L)
  expect_gte(fit$warm_start_uses, 1L)
  expect_false(fit$work_limit_reached)
  expect_true(all(diff(drop(fit$majorization_objective_path)) >= -1e-8))
  expect_true(fit$domain_valid)
  expect_gt(fit$min_predictor, 0)
  expect_lte(max(residual), fit$kkt_threshold + 1e-8)
  expect_equal(max(residual), fit$kkt_residual, tolerance = 1e-8)
})

test_that("SCAD multiplier preserves a positive unboundedness certificate", {
  moments <- cbind(rep(1, 8), rep(2, 8), rep(3, 8))
  fit <- HDEL:::scad_multiplier_test_bridge(
    moments, 0.01, 3.7,
    list(
      ipm_boundedness_check = TRUE,
      ipm_boundedness_max_iter = 1000L
    )
  )

  expect_false(fit$converged)
  expect_true(fit$unbounded)
  expect_true(fit$boundedness_checked)
  expect_gt(fit$boundedness_margin, 0)
  expect_identical(fit$status, "unbounded_unpenalized_direction")
})

test_that("outer inner-evaluation budgets return an explicit status", {
  set.seed(2810)
  n <- 8L
  p <- 12L
  x <- matrix(stats::rnorm(n * p), nrow = n)
  moment_fun <- function(theta) sweep(x, 2L, as.numeric(theta), "-")

  fit <- HDEL:::beta_solver(
    beta0 = colMeans(x), g_fun = moment_fun,
    nu = 0.3, tau = 0.02,
    opt_list = list(
      max_iter = 5L,
      pg_max_inner_calls = 1L,
      MAX_NT_ITER = 800L,
      pg_inner_kkt_abs_tol = 1e-3,
      pg_inner_kkt_rel_tol = 1e-2
    ),
    method = "PG", verbose = FALSE
  )

  expect_identical(fit$status, "inner_call_limit")
  expect_false(fit$converged)
  expect_equal(fit$niter, 0)
  expect_true(isTRUE(fit$diagnostics$inner_call_limit_reached))
  expect_equal(fit$diagnostics$inner_calls, 1)
})

test_that("two-SCAD PG reports both inner and outer diagnostics", {
  set.seed(2809)
  x <- matrix(stats::rnorm(50, 5, 5), ncol = 1)
  moment <- Moment(
    g = function(theta, x) {
      cbind(x[, 1] - theta[1], x[, 1]^2 - theta[1]^2 - 25)
    },
    x = x
  )
  problem <- ELproblem(
    moment,
    theta0 = c(theta1 = mean(x)),
    method = "PG",
    tuning = 0.1 / sqrt(50),
    tau = 5 / sqrt(50),
    multiplier_penalty = Penalty("SCAD"),
    solveropt = list(
      max_iter = 5L,
      pg_initial_step = 0.02,
      MAX_NT_ITER = 800L,
      target_gap = 1e-6
    )
  )
  fit <- psolve(problem)

  expect_s4_class(fit, "ELresultOPTIM")
  expect_identical(fit@diagnostics$multiplier_penalty, "SCAD")
  expect_identical(
    fit@diagnostics$multiplier_solver, "SCAD_LLA_with_weighted_IPM"
  )
  expect_true(isTRUE(fit@diagnostics$inner_majorization_converged))
  expect_true(isTRUE(fit@diagnostics$inner_majorization_monotone))
  expect_true(isTRUE(fit@diagnostics$inner_kkt_passed))
  expect_true(all(diff(fit@losses) <= 1e-8))
})
