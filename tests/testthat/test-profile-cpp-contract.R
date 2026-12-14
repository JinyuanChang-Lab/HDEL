test_that("compiled profile contract describes correctly specified estimation", {
  contract <- HDEL:::profile_contract_test_bridge(
    profile = "correct",
    theta_dimension = 5L,
    moment_dimension = 8L,
    correct_index = integer(),
    tuning = 0.1
  )

  expect_identical(contract$contract_version, "1.1")
  expect_identical(contract$name, "correct_specification")
  expect_identical(contract$stage, "estimation")
  expect_identical(contract$outer_penalty, "SCAD")
  expect_identical(contract$multiplier_penalty, "L1")
  expect_identical(contract$multiplier_solver, "convex_L1_IPM")
  expect_identical(contract$parameter_dimension, 5L)
  expect_identical(contract$penalized_coordinates, 1:5)
  expect_true(isTRUE(contract$shared_numerical_controls))
  expect_true(isTRUE(contract$backend_active))
})

test_that("two-SCAD profile is explicit in the compiled descriptor", {
  contract <- HDEL:::profile_contract_test_bridge(
    profile = "correct",
    theta_dimension = 3L,
    moment_dimension = 5L,
    correct_index = integer(0),
    tuning = 0.1,
    multiplier_penalty = "SCAD",
    multiplier_scad_shape = 3.7
  )

  expect_identical(contract$contract_version, "1.1")
  expect_identical(contract$multiplier_penalty, "SCAD")
  expect_identical(
    contract$multiplier_solver, "SCAD_LLA_with_weighted_IPM"
  )
  expect_equal(contract$multiplier_scad_shape, 3.7)
})

test_that("certified SCAD multiplier evaluations canonicalize inactive zeros", {
  set.seed(2901)
  moments <- scale(
    matrix(stats::rnorm(1200), nrow = 80, ncol = 15),
    center = TRUE, scale = FALSE
  )
  fit <- HDEL:::scad_multiplier_test_bridge(
    moments, nu = 0.08, scad_shape = 3.7,
    opt_list = list(
      MAX_NT_ITER = 1000L,
      target_gap = 1e-10,
      pg_zero_tol = 1e-6,
      pg_inner_kkt_abs_tol = 1e-8,
      pg_inner_kkt_rel_tol = 1e-7,
      scad_lla_param_tol = 1e-8,
      scad_lla_objective_tol = 1e-10
    )
  )

  expect_true(isTRUE(fit$converged))
  expect_true(isTRUE(fit$kkt_passed))
  expect_true(isTRUE(fit$zero_cleanup_attempted))
  expect_true(isTRUE(fit$zero_cleanup_accepted))
  expect_gt(fit$zero_cleanup_count, 0L)
  expect_lte(fit$zero_cleanup_max_abs, 1e-6)
  expect_true(all(fit$lambda == 0))
})

test_that("stable active SCAD branches receive deterministic polishing", {
  set.seed(812)
  moments <- scale(
    matrix(stats::rnorm(800), nrow = 80, ncol = 10),
    center = TRUE, scale = FALSE
  )
  moments <- sweep(moments, 2L, c(0.08, -0.08, rep(0, 8)), "+")
  n <- nrow(moments)
  for (stride in c(1L, 7L, 11L)) {
    rows <- (stride * (seq_len(n) - 1L)) %% n + 1L
    fit <- HDEL:::scad_multiplier_test_bridge(
      moments[rows, , drop = FALSE], nu = 0.05, scad_shape = 3.7,
      opt_list = list(
        MAX_NT_ITER = 1000L,
        target_gap = 1e-10,
        pg_zero_tol = 1e-6,
        pg_inner_kkt_abs_tol = 1e-8,
        pg_inner_kkt_rel_tol = 1e-7,
        scad_lla_param_tol = 1e-8,
        scad_lla_objective_tol = 1e-10
      )
    )

    expect_true(isTRUE(fit$converged))
    expect_true(isTRUE(fit$kkt_passed))
    expect_true(isTRUE(fit$active_polish_attempted))
    expect_true(isTRUE(fit$active_polish_accepted))
    expect_identical(fit$active_polish_status, "active_score_tolerance")
    expect_gt(fit$active_polish_iterations, 0L)
    expect_lt(fit$active_polish_final_residual,
              fit$active_polish_initial_residual)
    expect_lte(fit$active_polish_final_residual, 1e-12)
    expect_gte(fit$active_polish_objective_change, 0)
  }
})

test_that("weighted IPM validation bridge exposes independent stopping diagnostics", {
  set.seed(91)
  moments <- scale(matrix(stats::rnorm(160), nrow = 40, ncol = 4),
                   center = TRUE, scale = FALSE)
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = c(0.5, 1, 2, 4),
    opt_list = list(MAX_NT_ITER = 500L)
  )

  expect_length(fit$lambda, 4L)
  expect_true(all(is.finite(fit$lambda)))
  expect_true(is.finite(fit$objective))
  expect_true(is.finite(fit$kkt_residual))
  expect_identical(drop(fit$weights), c(0.5, 1, 2, 4))
  expect_true(all(c(
    "reported_duality_gap", "reported_relative_gap", "kkt_residual",
    "duality_gap_available", "stop_reason", "stopping_kkt_residual"
  ) %in% names(fit)))
})

test_that("positive multiplier weights use weighted dual scaling and KKT stopping", {
  set.seed(192)
  moments <- matrix(stats::rnorm(360), nrow = 60, ncol = 6)
  moments <- sweep(
    moments, 2L, seq(0.03, 0.15, length.out = 6), "+"
  )
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = c(0.25, 0.5, 1, 2, 3, 4),
    opt_list = list(
      MAX_NT_ITER = 1000L,
      target_gap = 1e-8,
      pg_inner_kkt_abs_tol = 1e-4,
      pg_inner_kkt_rel_tol = 1e-3
    )
  )

  expect_true(isTRUE(fit$converged))
  expect_true(isTRUE(fit$kkt_passed))
  expect_identical(fit$stop_reason, "kkt_and_duality_gap")
  expect_true(isTRUE(fit$duality_gap_available))
  expect_true(is.finite(fit$reported_duality_gap))
  expect_gte(fit$reported_duality_gap, 0)
  expect_true(is.finite(fit$reported_relative_gap))
  expect_gte(fit$reported_relative_gap, 0)
  expect_equal(fit$stopping_kkt_residual, fit$kkt_residual, tolerance = 1e-12)
})

test_that("zero multiplier weights are solved without auxiliary barriers", {
  set.seed(192)
  moments <- matrix(stats::rnorm(360), nrow = 60, ncol = 6)
  moments <- sweep(
    moments, 2L, seq(0.03, 0.15, length.out = 6), "+"
  )
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = c(0, 0, 1, 1, 1, 1),
    opt_list = list(
      MAX_NT_ITER = 1000L,
      target_gap = 1e-8,
      pg_inner_kkt_abs_tol = 1e-4,
      pg_inner_kkt_rel_tol = 1e-3
    )
  )

  expect_true(isTRUE(fit$converged))
  expect_true(isTRUE(fit$kkt_passed))
  expect_identical(fit$stop_reason, "full_coordinate_kkt")
  expect_false(isTRUE(fit$duality_gap_available))
  expect_true(is.nan(fit$reported_relative_gap))
  expect_lt(fit$iterations, 1000L)
  expect_equal(fit$stopping_kkt_residual, fit$kkt_residual, tolerance = 1e-12)
})

test_that("an entirely unpenalized multiplier block uses smooth Newton steps", {
  set.seed(21)
  moments <- matrix(stats::rnorm(180), nrow = 60, ncol = 3)
  moments <- sweep(moments, 2L, c(0.05, 0.10, 0.15), "+")
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = rep(0, 3),
    opt_list = list(MAX_NT_ITER = 1000L)
  )

  expect_true(isTRUE(fit$converged))
  expect_true(isTRUE(fit$kkt_passed))
  expect_false(isTRUE(fit$duality_gap_available))
  expect_identical(fit$stop_reason, "full_coordinate_kkt")
  expect_gt(fit$min_predictor, 0)
})

test_that("unpenalized positive directions are reported as noncoercive", {
  set.seed(410)
  n <- 12L
  moments <- cbind(diag(n), matrix(stats::rnorm(n * 4L), nrow = n))
  weights <- c(rep(0, n), rep(1, 4L))
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = weights,
    opt_list = list(ipm_boundedness_max_iter = 500L)
  )

  expect_false(isTRUE(fit$converged))
  expect_true(isTRUE(fit$boundedness_checked))
  expect_true(isTRUE(fit$unbounded_direction_detected))
  expect_gt(fit$boundedness_margin, 0)
  expect_identical(fit$stop_reason, "unbounded_unpenalized_direction")
  expect_identical(fit$route_stage, "boundedness_guard")
  expect_identical(fit$route_attempts, 0L)
})

test_that("bounded zero-weight coordinates continue to the IPM route", {
  set.seed(411)
  n <- 60L
  zero_coordinate <- rep(c(-1, 1), length.out = n)
  moments <- cbind(
    zero_coordinate,
    matrix(stats::rnorm(n * 5L), nrow = n)
  )
  weights <- c(0, rep(1, 5L))
  fit <- HDEL:::weighted_ipm_test_bridge(
    moments, nu = 0.08, weights = weights,
    opt_list = list(MAX_NT_ITER = 1000L)
  )

  expect_true(isTRUE(fit$boundedness_checked))
  expect_false(isTRUE(fit$unbounded_direction_detected))
  expect_true(isTRUE(fit$converged))
  expect_true(isTRUE(fit$raw_kkt_passed))
  expect_true(isTRUE(fit$scale_invariant_kkt_passed))
  expect_true(isTRUE(fit$domain_valid))
  expect_match(fit$route_stage, "^(original|normalized)_")
})

test_that("known-valid moments use a separate one-stage profile contract", {
  contract <- HDEL:::profile_contract_test_bridge(
    profile = "known_validity",
    theta_dimension = 2L,
    moment_dimension = 5L,
    correct_index = c(1L, 2L),
    tuning = 0.1
  )

  expect_identical(contract$name, "known_valid_moments")
  expect_identical(contract$stage, "estimation")
  expect_identical(contract$parameter_map,
                   "theta_and_xi_for_uncertain_moments")
  expect_identical(contract$parameter_dimension, 5L)
  expect_identical(contract$theta_dimension, 2L)
  expect_identical(contract$auxiliary_dimension, 3L)
  expect_identical(contract$multiplier_weight_rule,
                   "zero_on_known_and_one_on_uncertain")
  expect_identical(contract$outer_penalty, "SCAD_on_xi")
  expect_identical(contract$multiplier_penalty, "SCAD")
  expect_identical(contract$multiplier_solver,
                   "SCAD_LLA_with_weighted_IPM")
  expect_identical(contract$penalized_coordinates, 3:5)
  expect_equal(drop(contract$fixed_multiplier_weights), c(0, 0, 1, 1, 1))
  expect_true(isTRUE(contract$paper_contract_verified))
  expect_true(isTRUE(contract$shared_numerical_controls))
  expect_true(contract$backend_active)
})

test_that("unknown moment validity has distinct initial and adaptive contracts", {
  contract <- HDEL:::profile_contract_test_bridge(
    profile = "unknown_validity",
    theta_dimension = 2L,
    moment_dimension = 5L,
    correct_index = integer(),
    tuning = 0.1
  )

  expect_identical(contract$initial$name, "unknown_moment_validity")
  expect_identical(contract$initial$stage, "initial")
  expect_identical(contract$adaptive$stage, "adaptive")
  expect_identical(contract$initial$parameter_dimension, 7L)
  expect_identical(contract$initial$theta_dimension, 2L)
  expect_identical(contract$initial$auxiliary_dimension, 5L)
  expect_identical(contract$initial$outer_penalty, "L1_on_xi")
  expect_identical(contract$adaptive$outer_penalty,
                   "reciprocal_weighted_SCAD_on_xi")
  expect_identical(contract$initial$penalized_coordinates, 3:7)
  expect_equal(drop(contract$initial$penalty_weights), c(0, 0, rep(1, 5)))
  expect_equal(drop(contract$adaptive$penalty_weights),
               c(0, 0, 1, 1 / 2, 1 / 3, 1 / 4, 1 / 5))
  expect_identical(contract$initial$multiplier_weight_rule,
                   "max_abs_mean_g_theta_and_tau")
  expect_identical(contract$adaptive$multiplier_weight_rule,
                   "fixed_from_theta_init")
  expect_equal(drop(contract$initial_resolved_multiplier_weights), 1:5)
  expect_equal(drop(contract$adaptive_resolved_multiplier_weights), 1:5)
  expect_equal(drop(contract$initial_shifted_multiplier_weights), 2:6)
  expect_equal(drop(contract$adaptive_shifted_multiplier_weights), 1:5)
  expect_equal(drop(contract$initial_thresholded_multiplier_weights),
               c(0.5, 1, 2, 3, 4))
  expect_true(isTRUE(contract$initial$paper_contract_verified))
  expect_true(isTRUE(contract$adaptive$paper_contract_verified))
  expect_false(contract$initial$backend_active)
  expect_false(contract$adaptive$backend_active)
})

test_that("profile contracts reject inconsistent dimensions", {
  expect_error(
    HDEL:::profile_contract_test_bridge(
      "known_validity", 3L, 5L, c(1L, 2L), 0.1
    ),
    "at least theta_dimension"
  )
  expect_error(
    HDEL:::profile_contract_test_bridge(
      "unknown", 2L, 5L, integer(), 0.1
    ),
    "'correct', 'known_validity', or 'unknown_validity'",
    fixed = TRUE
  )
  expect_error(
    HDEL:::profile_contract_test_bridge(
      "unknown_validity", 2L, 5L, 1L, 0.1
    ),
    "does not accept correct_index"
  )
  expect_error(
    HDEL:::profile_contract_test_bridge(
      "known_validity", 2L, 5L, c(1L, 1L), 0.1
    ),
    "must not contain duplicates"
  )
  expect_error(
    HDEL:::profile_contract_test_bridge(
      "known_validity", 2L, 5L, c(1L, 2L), 0.1,
      xi_weights = c(1, 2, 3)
    ),
    "no longer accepted"
  )
})

test_that("MISSPEC compatibility results do not claim a verified paper contract", {
  set.seed(17)
  x <- matrix(stats::rnorm(40), nrow = 10, ncol = 4)
  moment_fun <- function(theta) {
    cbind(
      x[, 1] - theta[1], x[, 2] - theta[2],
      x[, 3] - theta[1], x[, 4] - theta[2]
    )
  }
  fit <- HDEL:::beta_solver(
    beta0 = c(0.2, -0.1),
    g_fun = moment_fun,
    nu = 0.2,
    tau = 0.05,
    opt_list = list(max_iter = 2L, MAX_NT_ITER = 100L),
    method = "MISSPEC",
    correct_index = 1:2,
    verbose = FALSE
  )

  expect_lte(fit$niter, 2L)
  expect_true(all(is.finite(fit$theta)))
  expect_true(isTRUE(fit$diagnostics$compatibility_backend))
  expect_identical(
    fit$diagnostics$profile$name,
    "legacy_misspecification_compatibility"
  )
  expect_identical(fit$diagnostics$profile$stage, "single_stage")
  expect_false(fit$diagnostics$profile$paper_contract_verified)
  expect_true(fit$diagnostics$profile$backend_active)
})
