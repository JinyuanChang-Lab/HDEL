make_inference_fixture <- function(theta = 0.25, converged = TRUE) {
  set.seed(42)
  x <- stats::rnorm(240, mean = 0.25)
  moment_fun <- function(theta, x) {
    residual <- x - theta[1]
    cbind(
      mean = residual,
      variance = residual^2 - 1,
      skew = residual^3
    )
  }
  problem <- ELproblem(
    Moment(g = moment_fun, x = x),
    theta0 = c(mu = theta), method = "PG", tuning = 0.1, parameter_bound = NULL
  )
  fit <- methods::new(
    "ELresultOPTIM",
    theta = c(mu = theta), lambda = c(0.01, 0.01, 0),
    method = "PG", niter = 1L, status = if (converged) {
      "stationarity"
    } else {
      "maximum_iterations"
    },
    converged = converged,
    diagnostics = list(full_stationarity_assessed = TRUE),
    losses = 0
  )
  list(problem = problem, fit = fit)
}

test_that("interval inference propagates backend convergence diagnostics", {
  fixture <- make_inference_fixture()
  control <- SolverControl(
    outer = list(max_iterations = 500L, parameter_tolerance = 1)
  )
  result <- infer(
    fixture$fit, fixture$problem, index = "mu", zeta = 0.1,
    control = control
  )

  expect_s4_class(result, "ELinference")
  expect_identical(result@status, "completed")
  expect_true(result@diagnostics$converged)
  expect_identical(result@diagnostics$profile_status, "converged")
  expect_true(result@diagnostics$outer_stationarity_passed)
  expect_lte(result@diagnostics$outer_stationarity_residual,
             result@diagnostics$outer_stationarity_threshold)
  expect_identical(result@diagnostics$profile_solver,
                   "shared_profiled_proximal_gradient")
  expect_equal(dim(result@ci), c(1L, 2L))
  expect_true(all(is.finite(result@ci)))
  expect_identical(rownames(result@ci), "mu")
  expect_equal(dim(result@diagnostics$transformation), c(3L, 1L))
  expect_lte(result@diagnostics$direction_constraint_residual[1L], 0.1 + 1e-6)
  expect_true(result@diagnostics$direction_constraint_passed)
  expect_equal(result@diagnostics$direction_constraint_threshold, 0.1 + 1e-6)
  expect_length(result@diagnostics$direction_constraint_violations, 0L)
  expect_length(result@diagnostics$profile_parameter, 1L)
  expect_identical(
    result@diagnostics$statistical_scope,
    "high_dimensional_transformed_normal"
  )
  expect_false(result@diagnostics$exact_profile_endpoint_assessed)
  expect_true(diagnose(result)$usable)
  expect_identical(diagnose(result)$quality, "numerically-completed")
  expect_equal(confint(result), result@ci)
  expect_error(confint(result, level = 0.90), "rerun infer")

  report <- summary(result)
  expect_s3_class(report, "summary.HDELinference")
  expect_identical(report$construction, "transformed_information_normal")
  expect_equal(report$intervals$estimate, unname(rowMeans(result@ci)))
  expect_equal(result@diagnostics$initial_estimate, fixture$fit@theta)
})

test_that("interval inference exposes inner failures instead of using them", {
  fixture <- make_inference_fixture(theta = 4)
  result <- infer(
    fixture$fit, fixture$problem, index = 1L, zeta = 0.1,
    solveropt = list(
      MAX_NT_ITER = 0L, ipm_fallback = FALSE,
      ipm_boundedness_check = FALSE
    )
  )

  expect_identical(result@status, "inner_solver_failure")
  expect_false(result@diagnostics$converged)
  expect_equal(result@diagnostics$inner_failures, 1)
  expect_true(all(is.nan(result@ci)))
})

test_that("interval inference distinguishes an infeasible direction problem", {
  set.seed(420)
  x <- matrix(stats::rnorm(90), nrow = 30L, ncol = 3L)
  moment_fun <- function(theta, x) {
    cbind(
      first = x[, 1L] - theta[1L],
      second = x[, 2L] - theta[1L],
      third = x[, 3L] - theta[1L]
    )
  }
  problem <- ELproblem(
    Moment(g = moment_fun, x = x),
    theta0 = c(identified = 0, unidentified = 0),
    method = "PG", tuning = 0.1, parameter_bound = NULL
  )
  fit <- methods::new(
    "ELresultOPTIM",
    theta = c(identified = 0, unidentified = 0),
    lambda = c(0, 0, 0), method = "PG", niter = 1L,
    status = "stationarity", converged = TRUE,
    diagnostics = list(full_stationarity_assessed = TRUE), losses = 0
  )

  result <- infer(
    fit, problem, index = "unidentified", zeta = 0.1,
    control = SolverControl(
      outer = list(max_iterations = 2L, parameter_tolerance = 1)
    )
  )

  expect_identical(result@status, "direction_problem_infeasible")
  expect_false(result@diagnostics$converged)
  expect_identical(result@diagnostics$direction_failures, 1L)
  expect_match(
    result@diagnostics$direction_failure_messages[[1L]],
    "primal infeasible"
  )
  expect_match(diagnose(result)$guidance, "is infeasible")
  expect_true(all(is.nan(result@ci)))
})

test_that("inference and testing reject non-converged estimates", {
  fixture <- make_inference_fixture(converged = FALSE)
  expect_error(
    infer(fixture$fit, fixture$problem, zeta = 0.1),
    "not converged"
  )
  expect_error(
    overid_test(fixture$fit, fixture$problem),
    "not converged"
  )
})

test_that("inference tuning is explicit and separate from estimation tuning", {
  fixture <- make_inference_fixture()
  expect_error(
    infer(fixture$fit, fixture$problem),
    "Supply the inference tuning 'zeta' explicitly"
  )
})

test_that("marginal empirical-likelihood ratio matches direct optimization", {
  values <- c(-1.4, -0.5, 0.2, 0.7, 1.6)
  control <- overid_control(simulations = 100L)
  result <- HDEL:::.overid_marginal_ratio(values, control)
  lower <- -1 / max(values[values > 0])
  upper <- -1 / min(values[values < 0])
  direct <- stats::optimize(
    function(lambda) -2 * sum(log1p(lambda * values)),
    interval = c(lower + 1e-8, upper - 1e-8), tol = 1e-12
  )

  expect_identical(result$status, "converged")
  expect_equal(result$value, -direct$objective, tolerance = 1e-8)
})

test_that("over-identification defaults to Rn and preserves RNG state", {
  fixture <- make_inference_fixture()
  set.seed(501)
  seed_before <- .Random.seed
  result <- overid_test(
    fixture$fit, fixture$problem,
    control = overid_control(simulations = 200L, store_reference = TRUE),
    seed = 99L
  )

  expect_identical(.Random.seed, seed_before)
  expect_s4_class(result, "ELoverid")
  expect_identical(result@status, "completed")
  expect_identical(result@J, result@Rn)
  expect_true(result@diagnostics$default_J)
  expect_identical(
    result@diagnostics$test_index_rule,
    "selected_multiplier_support"
  )
  expect_true(result@diagnostics$J_equals_Rn)
  expect_equal(result@diagnostics$tested_moment_count, length(result@J))
  expect_equal(
    result@diagnostics$selected_multiplier_count, length(result@Rn)
  )
  expect_equal(result@diagnostics$bias_eta, c(0.1, 0.1))
  expect_true(is.finite(result@diagnostics$bias_inner_kkt_discrepancy))
  expect_true(is.logical(result@diagnostics$bias_inner_kkt_passed))
  expect_length(result@diagnostics$W_eigenvalues, length(result@J))
  expect_true(all(is.finite(result@diagnostics$W_eigenvalues)))
  expect_length(result@reference_distribution, 200L)
  expect_true(is.finite(result@statistic))
  expect_true(is.finite(result@critical_value))
  expect_true(result@p_value > 0 && result@p_value <= 1)
  expect_true(result@diagnostics$rng$caller_state_restored)
  expect_equal(
    result@diagnostics$monte_carlo_p_resolution,
    1 / (result@simulations + 1)
  )

  report <- summary(result)
  expect_s3_class(report, "summary.HDELoverid")
  expect_equal(nrow(report$contributions), length(result@J))
  expect_true(all(diff(report$contributions$statistic) <= 0))
  expect_named(report$ranks, c("V_R", "information", "Q", "reference"))
})

test_that("over-identification supports the general J not equal to Rn case", {
  fixture <- make_inference_fixture()
  result <- overid_test(
    fixture$fit, fixture$problem, J = c(2L, 3L),
    control = overid_control(
      simulations = 200L, bias_correction = FALSE
    ),
    seed = 100L
  )

  expect_identical(result@status, "completed")
  expect_identical(result@J, c(2L, 3L))
  expect_identical(result@Rn, c(1L, 2L))
  expect_false(result@diagnostics$default_J)
  expect_identical(result@diagnostics$test_index_rule, "user_supplied")
  expect_identical(result@diagnostics$I, c(2L, 1L, 3L))
  expect_gte(result@diagnostics$W_rank, 1L)
  expect_length(result@contributions, 2L)
})

test_that("over-identification reports a cutoff consistent with the plus-one p-value", {
  fixture <- make_inference_fixture()
  ctl <- overid_control(simulations = 100L, store_reference = TRUE)
  alpha <- 0.0125
  result <- overid_test(fixture$fit, fixture$problem, alpha = alpha,
                        control = ctl, seed = 1L)
  reference <- result@reference_distribution
  expect_identical(fit_status(result), "completed")
  expect_equal(result@p_value, (1 + sum(reference >= result@statistic)) / 101)
  # A naive empirical quantile would reject despite p > alpha.
  expect_gt(result@statistic, stats::quantile(reference, 1 - alpha, type = 1))
  expect_gt(result@p_value, alpha)
  expect_identical(result@critical_value, max(reference))
  expect_false(result@reject)
  expect_identical(diagnostics(result)$critical_value_index, 100L)

  # Below Monte Carlo resolution, no finite cutoff can reject.
  low <- overid_test(fixture$fit, fixture$problem, alpha = 0.005,
                     control = ctl, seed = 1L)
  expect_identical(fit_status(low), "completed")
  expect_identical(low@reference_distribution, reference)
  expect_identical(low@statistic, result@statistic)
  expect_identical(low@p_value, result@p_value)
  expect_identical(low@critical_value, Inf)
  expect_false(low@reject)
  expect_identical(diagnostics(low)$critical_value_index, NA_integer_)
})

test_that("Monte Carlo cutoff handles ties and floating-point rank boundaries", {
  decision <- HDEL:::.overid_mc_decision
  expect_false(decision(2, c(1, 2, 2, 3), 3 / 5)$reject)
  expect_equal(decision(2, c(1, 2, 2, 3), 3 / 5)$p_value, 4 / 5)
  expect_true(decision(2.5, c(1, 2, 2, 3), 3 / 5)$reject)
  expect_false(decision(2, 2, 0.5)$reject)
  expect_true(decision(3, 2, 0.5)$reject)

  # The cutoff must agree with the p-value when (15 / 22) * 22 rounds down.
  on_boundary <- decision(7.5, 21:1, 15 / 22)
  expect_identical(on_boundary$critical_value_index, 7L)
  expect_identical(on_boundary$critical_value, 7)
  expect_true(on_boundary$reject)
  expect_false(decision(7.5, 21:1, 15 / 22 - .Machine$double.eps)$reject)

  for (ref in list(1, c(5, 0, 5, 1), (21:1) %% 7, (100:1) %% 11)) {
    levels <- unique(c(0.001, 0.05, 0.71, seq_along(ref) / (length(ref) + 1)))
    statistics <- unique(c(-1, ref, ref + 0.5, max(ref) + 1))
    agree <- vapply(levels, function(alpha) {
      all(vapply(statistics, function(statistic) {
        out <- decision(statistic, ref, alpha)
        identical(out$reject, out$p_value <= alpha) &&
          identical(out$reject, statistic > out$critical_value)
      }, logical(1L)))
    }, logical(1L))
    expect_true(all(agree))
  }
})

test_that("bias correction uses the fitted multiplier penalty, not the problem default", {
  set.seed(61L)
  x <- matrix(rnorm(180L), ncol = 3L)
  x <- sweep(x, 2L, colMeans(x) - c(0.22, -0.24, 0.3))
  moment <- Moment(g = function(theta, x) x - theta[1L], x = x)
  problem <- ELproblem(moment, theta0 = c(mu = 0), method = "PG",
                       tuning = 0.02, tau = 1, start_strategy = "user",
                       parameter_bound = NULL)
  scad_problem <- problem
  problem_multiplier_penalty(scad_problem) <- Penalty("SCAD")
  scad <- psolve(problem, multiplier_penalty = Penalty("SCAD"))
  expect_identical(fit_status(scad), "converged")
  before <- .Random.seed
  expect_error(overid_test(scad, problem), "requires an L1 multiplier penalty")
  expect_identical(.Random.seed, before)

  # Older fits with a recorded backend penalty must also be recognised.
  legacy <- scad
  legacy@diagnostics$fit_configuration <- NULL
  expect_error(overid_test(legacy, problem), "requires an L1 multiplier penalty")

  uncorrected <- overid_test(scad, problem, seed = 41L,
    control = overid_control(simulations = 100L, bias_correction = FALSE))
  expect_identical(fit_status(uncorrected), "completed")
  expect_identical(diagnostics(uncorrected)$multiplier_penalty, "SCAD")
  expect_null(diagnostics(uncorrected)$bias_eta)

  # Use a fit accurate enough for the independent, stricter test KKT check.
  l1 <- psolve(scad_problem, multiplier_penalty = Penalty("L1"),
    control = SolverControl(inner = list(kkt_abs_tolerance = 1e-8,
                                         kkt_rel_tolerance = 1e-8,
                                         target_gap = 1e-12)))
  expect_identical(fit_status(l1), "converged")
  corrected <- overid_test(l1, scad_problem, seed = 41L,
                           control = overid_control(simulations = 100L))
  expect_identical(fit_status(corrected), "completed")
  expect_identical(diagnostics(corrected)$multiplier_penalty, "L1")
  expect_true(diagnostics(corrected)$bias_inner_kkt_passed)
})

test_that("over-identification KKT warnings make a completed test unusable", {
  fixture <- make_inference_fixture()
  result <- overid_test(
    fixture$fit, fixture$problem,
    control = overid_control(simulations = 100L),
    seed = 102L
  )

  result@diagnostics$bias_inner_kkt_passed <- FALSE
  result@diagnostics$bias_inner_kkt_discrepancy <- 0.2
  result@diagnostics$bias_inner_kkt_threshold <- 0.01
  result@diagnostics$quality <- "numerical-warning"
  result@diagnostics$quality_reason <- paste(
    "The test statistic and Gaussian reference simulation completed,",
    "but the bias-correction multiplier failed its independent KKT check."
  )

  report <- diagnose(result)
  expect_false(report$usable)
  expect_identical(report$quality, "numerical-warning")
  expect_identical(
    report$failed_checks,
    "over-identification bias KKT"
  )
  expect_match(report$quality_reason, "failed its independent KKT check")
})

test_that("completed over-identification tests are usable when bias KKT passes", {
  fixture <- make_inference_fixture()
  result <- overid_test(
    fixture$fit, fixture$problem,
    control = overid_control(simulations = 100L),
    seed = 103L
  )

  result@diagnostics$bias_inner_kkt_passed <- TRUE
  result@diagnostics$bias_inner_kkt_discrepancy <- 0
  result@diagnostics$bias_inner_kkt_threshold <- 0.01
  result@diagnostics$quality <- "numerically-completed"

  report <- diagnose(result)
  expect_true(report$usable)
  expect_identical(report$quality, "numerically-completed")
  expect_length(report$failed_checks, 0L)
})

test_that("over-identification permits an empty selected parameter support", {
  fixture <- make_inference_fixture(theta = 0)
  result <- overid_test(
    fixture$fit, fixture$problem,
    control = overid_control(simulations = 100L),
    seed = 101L
  )

  expect_identical(result@status, "completed")
  expect_length(result@diagnostics$support_theta, 0L)
  expect_identical(result@diagnostics$information_rank, 0L)
  expect_length(result@diagnostics$bias_correction, 0L)
})

test_that("over-identification controls are revalidated at the interface", {
  fixture <- make_inference_fixture()
  invalid <- overid_control(simulations = 100L)
  invalid$simulations <- 0L
  expect_error(
    overid_test(fixture$fit, fixture$problem, control = invalid),
    "Invalid control"
  )
  expect_error(
    overid_control(simulations = 10.5),
    "positive integer"
  )

  legacy <- fixture$fit
  legacy@method <- "OPTIM"
  legacy@diagnostics$full_stationarity_assessed <- FALSE
  expect_error(
    overid_test(legacy, fixture$problem),
    "full stationarity certificate"
  )
})

test_that("paper-aligned example generators preserve dimensions and RNG", {
  set.seed(771)
  state <- .Random.seed
  linear <- simulate_hdel_linear(n = 12L, p = 15L, seed = 10L)
  expect_identical(.Random.seed, state)
  expect_s3_class(linear, "HDELExampleData")
  expect_identical(unname(linear$dimensions), c(12L, 15L, 15L))
  expect_equal(
    dim(linear$moment@moment_fun(linear$theta)),
    c(12L, 15L)
  )
  expect_equal(unname(linear$theta[seq_len(3L)]), c(1.5, 1.2, 1))

  null <- simulate_hdel_overid(n = 20L, p = 30L, a = 1, seed = 11L)
  alternative <- simulate_hdel_overid(
    n = 20L, p = 30L, a = 0.5, seed = 11L
  )
  expect_identical(.Random.seed, state)
  expect_identical(unname(null$dimensions), c(20L, 30L, 31L))
  expect_equal(
    dim(null$moment@moment_fun(null$theta)),
    c(20L, 31L)
  )
  expect_true(null$metadata$null)
  expect_false(alternative$metadata$null)
  expect_equal(null$metadata$covariance[1L, 1L], 25)
  expect_equal(alternative$metadata$covariance[1L, 1L], 12.5)
  expect_equal(null$metadata$covariance[2L, 3L], 0.3)

  repeated <- simulate_hdel_repeated(n = 8L, p = 12L, seed = 12L)
  expect_identical(.Random.seed, state)
  expect_identical(unname(repeated$dimensions), c(8L, 12L, 24L))
  expect_equal(
    dim(repeated$moment@moment_fun(repeated$theta)),
    c(8L, 24L)
  )
  expect_equal(unname(repeated$theta[c(1L, 2L, 5L)]), c(3, 1.5, 2))
})

test_that("inference and over-identification plots return their data", {
  fixture <- make_inference_fixture()
  interval <- infer(
    fixture$fit, fixture$problem, index = "mu", zeta = 0.1,
    control = SolverControl(
      outer = list(max_iterations = 500L, parameter_tolerance = 1)
    )
  )
  test <- overid_test(
    fixture$fit, fixture$problem,
    control = overid_control(simulations = 100L, store_reference = TRUE),
    seed = 14L
  )
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)
  expect_silent(interval_data <- plot(interval))
  expect_silent(contribution_data <- plot(test))
  expect_silent(reference_data <- plot(test, type = "reference"))
  expect_s3_class(interval_data, "data.frame")
  expect_s3_class(contribution_data, "data.frame")
  expect_length(reference_data, 100L)
})
