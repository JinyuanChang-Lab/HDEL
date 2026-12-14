make_unknown_validity_problem <- function(pi = 0.04, nu = 0.07,
                                          control = NULL) {
  set.seed(401)
  n <- 40L
  x <- matrix(stats::rnorm(n * 4L), nrow = n)
  moment <- Moment(
    g = function(theta, x) {
      cbind(
        x[, 1L] - theta[1L], x[, 2L] - theta[2L],
        x[, 3L] - theta[1L], x[, 4L] - theta[2L]
      )
    },
    x = x
  )
  if (is.null(control)) {
    control <- SolverControl(outer = list(
      max_iterations = 1000L,
      max_inner_evaluations = 10000L,
      initial_step = 0.01,
      parameter_tolerance = 1e-4,
      objective_tolerance = 1e-6,
      stationarity_abs_tolerance = 1e-4,
      stationarity_rel_tolerance = 1e-3
    ))
  }
  specification <- Misspecification(
    "unknown_moment_validity", pi = pi, nu = nu, tau = 0.1,
    penalize_theta = FALSE, adaptive_floor = 1e-8
  )
  ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MISSPEC",
    misspecification = specification, control = control
  )
}

unknown_logstar <- function(x, threshold) {
  ifelse(
    x >= threshold,
    log(pmax(x, threshold)),
    log(threshold) - 1.5 + 2 * x / threshold -
      0.5 * (x / threshold)^2
  )
}

unknown_scad <- function(x, tuning, shape = 3.7) {
  absolute <- abs(x)
  ifelse(
    absolute <= tuning,
    tuning * absolute,
    ifelse(
      absolute <= shape * tuning,
      (2 * shape * tuning * absolute - absolute^2 - tuning^2) /
        (2 * (shape - 1)),
      tuning^2 * (shape + 1) / 2
    )
  )
}

unknown_stage_objective <- function(problem, stage, adaptive = FALSE) {
  p <- length(problem@theta0)
  parameter <- stage$parameter_path[, ncol(stage$parameter_path)]
  theta <- parameter[seq_len(p)]
  xi <- parameter[p + seq_len(length(parameter) - p)]
  moments <- problem@moment@moment_fun(theta)
  adjusted <- sweep(moments, 2L, xi, "-")
  n <- nrow(adjusted)
  predictor <- 1 + drop(adjusted %*% stage$lambda)
  diagnostics <- stage$diagnostics
  smooth <- sum(unknown_logstar(predictor, 1 / n)) -
    n * stage$tuning$nu * sum(
      abs(stage$lambda) * diagnostics$resolved_multiplier_weights
    )
  penalty <- if (adaptive) {
    n * sum(
      unknown_scad(xi, stage$tuning$pi) *
        tail(diagnostics$outer_penalty_weights, length(xi))
    )
  } else {
    n * stage$tuning$pi * sum(abs(xi))
  }
  smooth + penalty
}

test_that("fixed-tuning unknown validity executes certified two-stage fit", {
  problem <- make_unknown_validity_problem()
  fit <- solve(problem)

  expect_s4_class(fit, "ELresultMISSPEC")
  expect_error(infer(fit, problem, index = 1L, zeta = 0.2),
               "one unrestricted xi per moment")
  expect_true(isTRUE(fit@converged))
  expect_identical(fit@status, "converged")
  expect_named(fit@stages, c("initial", "adaptive"))
  expect_true(fit@stages$initial$certified)
  expect_true(fit@stages$adaptive$certified)
  expect_equal(
    fit@stages$adaptive$parameter_path[, 1L],
    c(fit@stages$initial$theta, fit@stages$initial$xi),
    tolerance = 1e-12
  )
  expect_true(fit@diagnostics$initial_stage_certified)
  expect_true(fit@diagnostics$adaptive_stage_certified)
  expect_identical(fit@diagnostics$quality, "strict-certified")
  expect_identical(fit@diagnostics$stage_transition_policy, "adaptive")
  expect_identical(fit@diagnostics$certification_scope, "adaptive")
  expect_identical(
    fit@diagnostics$stage_plan$completed_stages,
    c("initial", "adaptive")
  )
  expect_null(fit@diagnostics$stage_plan$blocked_stage)
  expect_identical(
    fit@diagnostics$activation_scope,
    "unknown_validity_without_high_dimensional_theta_penalty"
  )
})

test_that("stage objectives and adaptive weights match independent formulas", {
  problem <- make_unknown_validity_problem()
  fit <- solve(problem)
  initial <- fit@stages$initial
  adaptive <- fit@stages$adaptive
  initial_moments <- problem@moment@moment_fun(initial$theta)
  initial_means <- colMeans(initial_moments)

  expect_equal(
    drop(initial$diagnostics$resolved_multiplier_weights),
    pmax(abs(initial_means), problem@misspecification@tau),
    tolerance = 1e-12
  )
  expect_equal(
    drop(adaptive$diagnostics$resolved_multiplier_weights),
    pmax(abs(initial_means), problem@misspecification@tau),
    tolerance = 1e-12
  )
  expect_equal(
    unname(drop(tail(
      adaptive$diagnostics$outer_penalty_weights, length(initial_means)
    ))),
    1 / pmax(abs(initial_means), problem@misspecification@adaptive_floor),
    tolerance = 1e-12
  )
  expect_equal(
    tail(initial$objective_path, 1L),
    unknown_stage_objective(problem, initial, adaptive = FALSE),
    tolerance = 1e-8
  )
  expect_equal(
    tail(adaptive$objective_path, 1L),
    unknown_stage_objective(problem, adaptive, adaptive = TRUE),
    tolerance = 1e-8
  )
})

test_that("the optional strict rule still requires initial certification", {
  control <- SolverControl(outer = list(
    max_iterations = 1L,
    max_inner_evaluations = 20L,
    initial_step = 0.01
  ))
  problem <- make_unknown_validity_problem(control = control)
  fit <- psolve(problem, stage_transition = "strict")

  expect_false(fit@converged)
  expect_match(fit@status, "^initial_stage_")
  expect_null(fit@stages$adaptive)
  expect_identical(fit@diagnostics$stage_status$adaptive, "not_run")
  expect_identical(fit@diagnostics$stage_plan$completed_stages, "initial")
  expect_identical(fit@diagnostics$stage_plan$blocked_stage, "adaptive")
  expect_identical(fit@diagnostics$quality, "failed")
})

test_that("balanced initial stages require explicit transition opt-in", {
  control <- SolverControl(outer = list(
    max_iterations = 20L,
    max_inner_evaluations = 1000L,
    initial_step = 0.01
  ))
  problem <- make_unknown_validity_problem(control = control)

  strict_fit <- psolve(problem, stage_transition = "strict")
  expect_null(strict_fit@stages$adaptive)
  expect_identical(
    strict_fit@diagnostics$initial_stage_quality,
    "balanced-approximate"
  )

  expect_warning(
    approximate_fit <- solve(problem, stage_transition = "approximate"),
    "balanced-approximate initial fit"
  )
  expect_false(approximate_fit@converged)
  expect_identical(
    approximate_fit@diagnostics$quality, "balanced-approximate"
  )
  expect_false(approximate_fit@diagnostics$initial_stage_certified)
  expect_true(approximate_fit@diagnostics$stage_transition_used)
  expect_identical(
    approximate_fit@diagnostics$statistical_completion, "two-stage"
  )
  expect_false(is.null(approximate_fit@stages$adaptive))
})

test_that("tuning records an explicit balanced stage transition", {
  control <- SolverControl(outer = list(
    max_iterations = 20L,
    max_inner_evaluations = 1000L,
    initial_step = 0.01
  ))
  problem <- make_unknown_validity_problem(control = control)
  grid <- TuningGrid(
    "custom",
    pi = list(initial = 0.04, adaptive = 0.04),
    nu = list(initial = 0.07, adaptive = 0.07)
  )

  expect_warning(
    selection <- tune(
      problem, grid,
      eligibility = "approximate",
      stage_transition = "approximate"
    ),
    "balanced-approximate initial fit"
  )
  expect_identical(selection@selected, 1L)
  expect_identical(
    selection@metadata$stage_transition_policy, "approximate"
  )
  expect_identical(
    selection@metadata$initial_candidates$quality,
    "balanced-approximate"
  )
  expect_identical(selection@candidates$quality, "balanced-approximate")
  expect_s4_class(selected_fit(selection), "ELresultMISSPEC")
})

test_that("unknown-validity penalties cannot be silently substituted", {
  problem <- make_unknown_validity_problem()
  expect_error(
    psolve(problem, penalty = Penalty("L1")),
    "fixes its adaptive xi penalty"
  )
})

test_that("default fixed and BIC fits share admission and the final certificate", {
  control <- SolverControl(outer = list(
    max_iterations = 20L, max_inner_evaluations = 1000L, initial_step = 0.01,
    approximate_stationarity_factor = 0.001
  ))
  problem <- make_unknown_validity_problem(control = control)
  fixed <- psolve(problem)
  expect_false(fixed@stages$initial$certified)
  expect_identical(fixed@stages$initial$quality, "failed")
  expect_false(is.null(fixed@stages$adaptive))
  expect_identical(fixed@converged, fixed@stages$adaptive$certified)
  expect_identical(fixed@diagnostics$certification_scope, "adaptive")
  expect_false(any(grepl("Stage status|initial=", capture.output(show(fixed)))))
  if (!isTRUE(fixed@converged)) {
    expect_false(any(grepl("Final coefficients", capture.output(show(fixed)))))
  }
  g <- TuningGrid("custom", xi_tuning = 0.04, lambda_tuning = 0.07)
  result <- tune(problem, g)
  expect_true(result@metadata$initial_candidates$transition_eligible)
  expect_identical(result@metadata$initial_selected, 1L)
  expect_identical(result@candidates$certified, fixed@stages$adaptive$certified)
  expect_equal(coef(result@fits[[1L]]), coef(fixed), tolerance = 1e-12)
  for (stage in c("initial", "adaptive")) {
    s <- fixed@stages[[stage]]
    G <- problem@moment@moment_fun(s$theta)
    bic <- log(max(mean(colMeans(sweep(G,2L,s$xi,"-"))^2), .Machine$double.xmin)) +
      sum(abs(c(s$theta,s$xi,s$lambda)) > 1e-6) * log(nrow(G)) / nrow(G)
    recorded <- if (stage == "initial") result@metadata$initial_candidates$BIC else
      result@candidates$BIC
    expect_equal(recorded, bic, tolerance = 1e-12)
  }
})

test_that("finite first-stage fits with unusable weights do not enter stage two", {
  problem <- make_unknown_validity_problem()
  problem@moment <- Moment(g = function(theta, x) x, x = matrix(0, 40L, 4L))
  problem@misspecification@adaptive_floor <- 0
  fixed <- psolve(problem)
  expect_null(fixed@stages$adaptive)
  expect_false(fixed@converged)
  result <- tune(problem, TuningGrid("custom", xi_tuning = 0.04, lambda_tuning = 0.07))
  expect_false(result@metadata$initial_candidates$transition_eligible)
  expect_identical(result@metadata$failed_stage, "initial")
  expect_length(result@selected, 0L)
})

test_that("B-grid tuning selects initial stage before adaptive stage", {
  problem <- make_unknown_validity_problem()
  selection <- tune(
    problem,
    TuningGrid(rule = "B", npoints = 2L),
    eligibility = "finite"
  )

  expect_s4_class(selection, "ELTuningResult")
  expect_equal(nrow(selection@metadata$initial_candidates), 4L)
  expect_equal(nrow(selection@candidates), 4L)
  expect_length(selection@metadata$initial_selected, 1L)
  expect_true(all(is.finite(selection@metadata$initial_candidates$BIC)))
  expect_true(all(is.finite(selection@candidates$BIC)))
  expect_s4_class(selected_fit(selection), "ELresultMISSPEC")
  selected_diagnostics <- diagnostics(selected_fit(selection))
  expect_named(selected_diagnostics$stage_tuning, c("initial", "adaptive"))
  conf <- selected_diagnostics$fit_configuration
  expect_identical(conf$stage_tuning, selected_diagnostics$stage_tuning)
  expect_equal(conf$lambda_tuning, conf$stage_tuning$adaptive$nu)
  expect_equal(conf$xi_tuning, conf$stage_tuning$adaptive$pi)
  expect_identical(conf$xi_index, selected_fit(selection)@xi_index)
  expect_length(conf$known_valid_index, 0L)
})
