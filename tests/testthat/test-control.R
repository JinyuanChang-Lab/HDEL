make_control_test_moment <- function() {
  x <- matrix(seq_len(8), ncol = 2)
  Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
}

test_that("one control contract covers all optimization stages", {
  balanced <- SolverControl()
  accurate <- SolverControl("accurate")

  expect_s4_class(balanced, "SolverControl")
  expect_identical(balanced@accuracy, "balanced")
  expect_gt(accurate@outer$max_iterations, balanced@outer$max_iterations)
  expect_identical(accurate@outer$max_iterations, 4000L)
  expect_gt(
    accurate@outer$max_inner_evaluations,
    balanced@outer$max_inner_evaluations
  )
  expect_identical(accurate@outer$max_inner_evaluations, 10000L)
  expect_gt(
    accurate@inner$max_newton_iterations,
    balanced@inner$max_newton_iterations
  )
  expect_equal(
    accurate@outer$stationarity_abs_tolerance,
    balanced@outer$stationarity_abs_tolerance
  )
  expect_equal(
    accurate@inner$kkt_abs_tolerance,
    balanced@inner$kkt_abs_tolerance
  )
  expect_equal(balanced@outer$approximate_stationarity_factor, 50)
  expect_equal(accurate@outer$approximate_stationarity_factor, 50)
  expect_identical(balanced@sampling$burn_in, "auto")
  expect_identical(balanced@sampling$mh_thinning, 1L)
  expect_identical(balanced@sampling$mh_proposal_scale, "auto")
  expect_equal(balanced@sampling$mamis_initial_covariance_scale, 1)
  expect_equal(balanced@sampling$mamis_stage_minimum_ess_fraction, 0.01)
  expect_identical(balanced@sampling$mamis_degeneracy_patience, 3L)
  expect_identical(balanced@sampling$mamis_degeneracy_action, "warn")
  expect_equal(balanced@sampling$mamis_covariance_condition_limit, 1e10)
  expect_error(
    SolverControl(outer = list(approximate_stationarity_factor = 0)),
    "must be a positive"
  )
  expect_false(any(grepl("stage", names(balanced@outer), ignore.case = TRUE)))
})

test_that("structured controls map to compatibility options", {
  control <- SolverControl(
    inner = list(target_gap = 2e-5),
    outer = list(max_iterations = 17L, initial_step = 2e-3)
  )
  options <- HDEL:::.as_legacy_solver_options(
    control,
    overrides = list(max_iter = 19L)
  )

  expect_equal(options$target_gap, 2e-5)
  expect_identical(options$max_iter, 19L)
  expect_equal(options$pg_initial_step, 2e-3)
  expect_identical(options$pg_accelerator, "none")
  expect_identical(options$pg_accelerator_max_iter, 100L)
  expect_equal(options$pg_accelerator_learning_rate, 0.005)
  expect_equal(options$pg_accelerator_clip, 2)
  expect_identical(options$pg_trace_interval, 10L)
  expect_identical(options$pg_step_initialization, "reset")
  expect_identical(options$pg_step_growth_interval, 5L)
  expect_identical(options$pg_safeguard_refresh_interval, 50L)
  expect_equal(options$pg_safeguard_improvement_tol, 1e-3)
  expect_identical(options$pg_correction_metric, "identity")
  expect_identical(options$preconmat, "identity")
  expect_true(isTRUE(options$ipm_fallback))
  expect_true(isTRUE(options$ipm_boundedness_check))
  expect_identical(options$ipm_boundedness_max_iter, 500L)
  expect_identical(options$scad_lla_max_iter, 50L)
  expect_identical(options$scad_lla_max_total_inner_iter, 5000L)
  expect_identical(options$pg_max_inner_calls, 1000L)
  expect_identical(options$burn_in, 0L)
  expect_true(options$burn_in_auto)
  expect_identical(options$mh_thinning, 1L)
  expect_equal(options$mh_proposal_scale, 0)
  expect_equal(options$mamis_initial_covariance_scale, 1)
  expect_equal(options$mamis_stage_minimum_ess_fraction, 0.01)
  expect_identical(options$mamis_degeneracy_patience, 3L)
  expect_identical(options$mamis_degeneracy_action, "warn")
  expect_equal(options$mamis_covariance_condition_limit, 1e10)
  expect_identical(options$beta_norm, "inf")
  expect_identical(options$beta_bound, Inf)
  expect_null(attr(options, "hdel_sampling_bounds"))
  expect_equal(options$scad_lla_param_tol, 1e-6)
  expect_equal(options$scad_lla_objective_tol, 1e-8)
  expect_error(
    SolverControl(outer = list(stage1_max_iterations = 10L)),
    "Unknown outer control"
  )
})

test_that("sampling warmup and parameter-domain controls are explicit", {
  no_warmup <- SolverControl(sampling = list(
    mh_iterations = 20L,
    burn_in = 0L,
    mh_thinning = 2L,
    parameter_norm = "l2",
    parameter_bound = 3
  ))
  options <- HDEL:::.as_legacy_solver_options(no_warmup)

  expect_identical(options$burn_in, 0L)
  expect_false(options$burn_in_auto)
  expect_identical(options$mh_thinning, 2L)
  expect_identical(options$beta_norm, "l2")
  expect_equal(options$beta_bound, 3)
  expect_error(
    SolverControl(sampling = list(burn_in = 1.5)),
    "non-negative integer"
  )
  expect_error(
    SolverControl(sampling = list(mh_iterations = 20L, burn_in = 20L)),
    "must be smaller"
  )
  expect_error(
    SolverControl(sampling = list(mh_thinning = 0L)),
    "positive"
  )
  expect_error(
    SolverControl(sampling = list(mh_thinning = 1.5)),
    "positive integer"
  )
  expect_error(
    SolverControl(sampling = list(
      mh_iterations = 20L, burn_in = 10L, mh_thinning = 11L
    )),
    "at least one retained"
  )
  expect_error(
    SolverControl(sampling = list(parameter_norm = "l0")),
    "must be 'inf', 'l1', or 'l2'",
    fixed = TRUE
  )
  expect_error(
    SolverControl(sampling = list(acceptance_rate_range = c(0.8, 0.2))),
    "0 <= lower < upper <= 1",
    fixed = TRUE
  )
  expect_error(
    SolverControl(sampling = list(degrees_of_freedom = 2)),
    "must exceed two"
  )
  expect_s4_class(
    SolverControl(sampling = list(degrees_of_freedom = 5)),
    "SolverControl"
  )
  expect_error(
    SolverControl(sampling = list(mamis_stage_minimum_ess_fraction = 1.1)),
    "must lie in [0, 1]", fixed = TRUE
  )
  expect_error(
    SolverControl(sampling = list(mamis_degeneracy_patience = 1.5)),
    "positive integer"
  )
  expect_error(
    SolverControl(sampling = list(mamis_degeneracy_action = "ignore")),
    "must be 'warn' or 'stop'", fixed = TRUE
  )
  expect_error(
    SolverControl(sampling = list(mamis_covariance_condition_limit = 1)),
    "must exceed one"
  )
})

test_that("sampling proposal scales are explicit and validated", {
  configured <- SolverControl(sampling = list(
    mh_proposal_scale = 0.025,
    mamis_initial_covariance_scale = 0.4
  ))
  options <- HDEL:::.as_legacy_solver_options(configured)

  expect_equal(options$mh_proposal_scale, 0.025)
  expect_equal(options$mamis_initial_covariance_scale, 0.4)
  expect_error(
    SolverControl(sampling = list(mh_proposal_scale = 0)),
    "positive finite"
  )
  expect_error(
    SolverControl(sampling = list(mh_proposal_scale = "fixed")),
    "positive finite"
  )
  expect_error(
    SolverControl(sampling = list(mamis_initial_covariance_scale = 0)),
    "positive finite"
  )
})

test_that("saved controls from earlier versions receive new defaults", {
  legacy <- SolverControl()
  legacy@sampling$mh_proposal_scale <- NULL
  legacy@sampling$mh_thinning <- NULL
  legacy@sampling$mamis_initial_covariance_scale <- NULL
  legacy@sampling$mamis_stage_minimum_ess_fraction <- NULL
  legacy@sampling$mamis_degeneracy_patience <- NULL
  legacy@sampling$mamis_degeneracy_action <- NULL
  legacy@sampling$mamis_covariance_condition_limit <- NULL

  options <- HDEL:::.as_legacy_solver_options(legacy)
  summary <- HDEL:::.control_summary(legacy)

  expect_equal(options$mh_proposal_scale, 0)
  expect_identical(options$mh_thinning, 1L)
  expect_equal(options$mamis_initial_covariance_scale, 1)
  expect_equal(options$mamis_stage_minimum_ess_fraction, 0.01)
  expect_identical(options$mamis_degeneracy_patience, 3L)
  expect_identical(options$mamis_degeneracy_action, "warn")
  expect_equal(options$mamis_covariance_condition_limit, 1e10)
  expect_identical(summary$sampling$mh_proposal_scale, "auto")
  expect_identical(summary$sampling$mh_thinning, 1L)
  expect_equal(summary$sampling$mamis_initial_covariance_scale, 1)
})

test_that("outer diagnostic traces use one shared positive interval", {
  control <- SolverControl(outer = list(trace_interval = 7L))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$pg_trace_interval, 7L)
  expect_error(
    SolverControl(outer = list(trace_interval = 0L)),
    "must be a positive"
  )
})

test_that("outer line-search initialization is explicit and shared", {
  control <- SolverControl(outer = list(
    step_initialization = "safeguarded",
    step_growth_interval = 7L,
    safeguard_refresh_interval = 25L,
    safeguard_improvement_tolerance = 0.01
  ))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$pg_step_initialization, "safeguarded")
  expect_identical(options$pg_step_growth_interval, 7L)
  expect_identical(options$pg_safeguard_refresh_interval, 25L)
  expect_equal(options$pg_safeguard_improvement_tol, 0.01)
  expect_error(
    SolverControl(outer = list(step_initialization = "stage_specific")),
    "must be 'reset', 'previous', 'controlled', or 'safeguarded'",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(step_growth_interval = 0L)),
    "must be a positive",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(safeguard_refresh_interval = 0L)),
    "must be a positive",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(safeguard_improvement_tolerance = 1)),
    "must be smaller than one",
    fixed = TRUE
  )
})

test_that("bounded-normalized acceleration is one shared optional control", {
  control <- SolverControl(outer = list(
    accelerator = "bounded_normalized",
    accelerator_iterations = 25L,
    accelerator_learning_rate = 0.004,
    accelerator_clip = 4,
    accelerator_beta2 = 0.99
  ))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$pg_accelerator, "bounded_normalized")
  expect_identical(options$pg_accelerator_max_iter, 25L)
  expect_equal(options$pg_accelerator_learning_rate, 0.004)
  expect_equal(options$pg_accelerator_clip, 4)
  expect_equal(options$pg_accelerator_beta2, 0.99)
  expect_error(
    SolverControl(outer = list(accelerator = "raw_adam")),
    "must be 'none' or 'bounded_normalized'",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(accelerator_clip = 0.5)),
    "must be at least one",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(
      accelerator = "bounded_normalized",
      accelerator_iterations = 100L,
      max_inner_evaluations = 101L
    )),
    "leave work for deterministic stationarity correction",
    fixed = TRUE
  )
})

test_that("the frozen correction metric requires bounded acceleration", {
  control <- SolverControl(outer = list(
    accelerator = "bounded_normalized",
    correction_metric = "frozen_accelerator"
  ))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$pg_correction_metric, "frozen_accelerator")
  expect_error(
    SolverControl(outer = list(correction_metric = "coordinate_adam")),
    "must be 'identity' or 'frozen_accelerator'",
    fixed = TRUE
  )
  expect_error(
    SolverControl(outer = list(correction_metric = "frozen_accelerator")),
    "requires outer$accelerator = 'bounded_normalized'",
    fixed = TRUE
  )
})

test_that("inner safeguards remain user configurable", {
  control <- SolverControl(inner = list(
    preconditioner = "diag",
    fallback = FALSE,
    boundedness_check = FALSE,
    boundedness_max_iterations = 250L
  ))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$preconmat, "diag")
  expect_false(options$ipm_fallback)
  expect_false(options$ipm_boundedness_check)
  expect_identical(options$ipm_boundedness_max_iter, 250L)
  expect_error(
    SolverControl(inner = list(preconditioner = "dense")),
    "must be 'identity' or 'diag'",
    fixed = TRUE
  )
  expect_error(
    SolverControl(inner = list(fallback = NA)),
    "single non-missing logical"
  )
})

test_that("SCAD multiplier majorization uses the shared inner controls", {
  control <- SolverControl(inner = list(
    scad_majorization_max_iterations = 75L,
    scad_majorization_max_total_inner_iterations = 2500L,
    scad_majorization_parameter_tolerance = 2e-7,
    scad_majorization_objective_tolerance = 3e-9
  ))
  options <- HDEL:::.as_legacy_solver_options(control)

  expect_identical(options$scad_lla_max_iter, 75L)
  expect_identical(options$scad_lla_max_total_inner_iter, 2500L)
  expect_equal(options$scad_lla_param_tol, 2e-7)
  expect_equal(options$scad_lla_objective_tol, 3e-9)
  expect_error(
    SolverControl(inner = list(scad_majorization_max_iterations = 0L)),
    "must be a positive"
  )
  expect_error(
    SolverControl(inner = list(
      scad_majorization_max_total_inner_iterations = 0L
    )),
    "must be a positive"
  )
  expect_error(
    SolverControl(outer = list(max_inner_evaluations = 0L)),
    "must be a positive"
  )
})

test_that("ELproblem stores and replaces solver controls", {
  problem <- ELproblem(
    make_control_test_moment(),
    theta0 = c(mu1 = 0, mu2 = 0),
    method = "PG"
  )
  expect_identical(solver_control(problem)@accuracy, "balanced")

  solver_control(problem) <- SolverControl("accurate")
  expect_identical(solver_control(problem)@accuracy, "accurate")
})
