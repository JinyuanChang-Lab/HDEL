make_sampling_status_problem <- function() {
  set.seed(17)
  n <- 30L
  x <- matrix(stats::rnorm(n * 4L), nrow = n)
  list(
    initial = c(0, 0),
    moment = function(theta) {
      cbind(
        x[, 1L] - theta[1L], x[, 2L] - theta[2L],
        x[, 3L] - theta[1L], x[, 4L] - theta[2L]
      )
    }
  )
}

test_that("MH reports multiplier failures and route diagnostics", {
  problem <- make_sampling_status_problem()
  set.seed(18)
  fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(iter_sl = 20L, burn_in = 10L, MAX_NT_ITER = 300L),
    method = "MH"
  )

  expect_identical(fit$niter, 20L)
  expect_equal(fit$accept_ratio, fit$accept_rio)
  expect_true(isTRUE(fit$converged))
  expect_identical(fit$status, "completed")
  expect_identical(fit$inner_solver_failures, 0L)
  expect_true(is.list(fit$diagnostics))
  expect_identical(fit$diagnostics$sampling_contract_version, "1.3")
  expect_identical(fit$diagnostics$inner_solver_failures, 0L)
  expect_true(fit$diagnostics$sampler_completed)
  expect_true(fit$diagnostics$final_inner_solver_converged)
  expect_true(fit$diagnostics$final_inner_kkt_passed)
  expect_true(fit$diagnostics$final_inner_domain_valid)
  expect_true(fit$diagnostics$final_target_valid)
  expect_true(is.finite(fit$diagnostics$final_inner_kkt_residual))
  expect_true(is.finite(fit$diagnostics$final_inner_kkt_threshold))
  expect_identical(fit$diagnostics$proposal_scale_source, "automatic")
  expect_identical(fit$diagnostics$warmup_iterations, 10L)
  expect_identical(fit$diagnostics$sampling_iterations, 10L)
  expect_identical(fit$diagnostics$chain_columns, 21L)
  expect_identical(fit$diagnostics$retained_draws, 10L)
  expect_identical(as.integer(fit$diagnostics$retained_columns), 12:21)
  expect_identical(fit$diagnostics$mh_thinning, 1L)
  expect_length(fit$diagnostics$proposal_scale_history, 20L)
  expect_length(fit$diagnostics$accepted_history, 20L)
  expect_equal(
    drop(fit$beta_est),
    rowMeans(fit$beta_draws[, 12L:21L, drop = FALSE]),
    tolerance = 1e-14
  )
  expect_match(fit$inner_route_stage, "^(original|normalized)_")

  result <- HDEL:::make_ELresult(fit)
  expect_s4_class(result, "ELresultMH")
  expect_identical(result@status, fit$status)
  expect_identical(
    result@diagnostics$inner_route_stage, fit$inner_route_stage
  )
  expect_equal(acceptance_rate(result, "overall"), fit$accept_ratio)
  expect_equal(
    ncol(parameter_draws(result)), fit$diagnostics$retained_draws
  )
  expect_equal(ncol(parameter_draws(result, retained = FALSE)), 21L)
  expect_identical(diagnose(result)$quality, "sampling-completed")
  expect_true(diagnose(result)$sampling_usable)
  proposal <- proposal_history(result)
  expect_equal(nrow(proposal), 20L)
  expect_identical(proposal$phase, c(rep("warmup", 10L), rep("sampling", 10L)))
  expect_equal(proposal$proposal_scale[1L],
               fit$diagnostics$initial_proposal_scale)
  expect_equal(proposal$proposal_scale[11L],
               fit$diagnostics$final_proposal_scale)

  failed_kkt <- fit
  failed_kkt$diagnostics$final_inner_kkt_passed <- FALSE
  failed_result <- HDEL:::make_ELresult(failed_kkt)
  expect_identical(diagnose(failed_result)$quality, "sampling-failed")
  expect_false(diagnose(failed_result)$sampling_usable)
})

test_that("MAMIS reports the exact draw count and stable timing diagnostics", {
  problem <- make_sampling_status_problem()
  set.seed(19)
  fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 5L, nk_step = 2L, MAX_NT_ITER = 300L
    ),
    method = "MAMIS"
  )

  expect_identical(fit$niter, 12L)
  expect_true(isTRUE(fit$converged))
  expect_identical(fit$status, "completed")
  expect_identical(length(fit$stage_seconds), 2L)
  expect_true(all(is.finite(fit$stage_seconds)))
  expect_true(is.finite(fit$final_weight_seconds))
  expect_identical(fit$inner_solver_failures, 0L)
  expect_true(is.list(fit$diagnostics))
  expect_identical(fit$diagnostics$sampling_contract_version, "1.3")
  expect_identical(fit$diagnostics$inner_solver_failures, 0L)
  expect_true(fit$diagnostics$weights_finite)
  expect_true(fit$diagnostics$final_inner_kkt_passed)
  expect_true(fit$diagnostics$final_inner_domain_valid)
  expect_true(fit$diagnostics$final_target_valid)
  expect_identical(
    fit$diagnostics$weight_stabilization, "max_shift_log_sum_exp"
  )
  expect_identical(fit$diagnostics$positive_weights, 12L)
  expect_true(is.finite(fit$diagnostics$weight_ess))
  expect_length(fit$log_weights, 12L)
  expect_false(anyNA(fit$log_weights))
  expect_true(all(is.finite(
    fit$diagnostics$stage_maximum_normalized_weight
  )))
  expect_true(all(
    fit$diagnostics$stage_maximum_normalized_weight > 0 &
      fit$diagnostics$stage_maximum_normalized_weight <= 1
  ))
  expect_true(all(fit$diagnostics$stage_weight_entropy >= 0))
  expect_true(all(fit$diagnostics$stage_entropy_ess >= 1))
  expect_true(all(fit$diagnostics$stage_weights_valid == 1L))
  expect_true(all(fit$diagnostics$stage_update_applied == 1L))
  expect_true(all(fit$diagnostics$stage_covariance_update_valid == 1L))
  expect_length(fit$diagnostics$stage_covariance_recovery, 2L)
  expect_false(isTRUE(fit$diagnostics$persistent_weight_degeneracy))
  expect_equal(
    fit$diagnostics$proposal_covariance_to_scale_factor, 1 / 3,
    tolerance = 1e-15
  )
  expect_identical(
    fit$diagnostics$proposal_covariance_definition, "covariance"
  )
  expect_equal(fit$diagnostics$initial_covariance_scale, 1)
  expect_equal(dim(fit$diagnostics$proposal_means), c(2L, 3L))
  expect_equal(dim(fit$diagnostics$proposal_covariances), c(2L, 2L, 3L))
  expect_match(fit$inner_route_stage, "^(original|normalized)_")

  result <- HDEL:::make_ELresult(fit)
  expect_s4_class(result, "ELresultMAMIS")
  expect_identical(result@niter, 12L)
  expect_identical(result@status, fit$status)
  report_only <- c("weight_entropy", "entropy_ess", "maximum_normalized_weight")
  expect_false(any(report_only %in% names(fit$diagnostics)))
  expect_false(any(report_only %in% names(result@diagnostics)))
  raw_weights <- importance_weights(result, normalize = FALSE)
  normalized <- raw_weights / sum(raw_weights)
  entropy <- -sum(normalized[normalized > 0] * log(normalized[normalized > 0]))
  report <- diagnostics(result)
  expect_equal(report[report_only], list(
    weight_entropy = entropy, entropy_ess = exp(entropy),
    maximum_normalized_weight = max(normalized)
  ))
  expect_false(any(report_only %in% names(result@diagnostics)))
  old_result <- result
  old_result@diagnostics[report_only] <- report[report_only]
  expect_identical(diagnostics(old_result), report)
  expect_equal(sum(importance_weights(result)), 1, tolerance = 1e-14)
  expect_equal(
    importance_weights(result, normalize = FALSE, log = TRUE),
    drop(fit$log_weights),
    tolerance = 0
  )
  expect_equal(
    exp(importance_weights(result, log = TRUE)),
    importance_weights(result),
    tolerance = 1e-15
  )
  expect_equal(
    effective_sample_size(result), fit$diagnostics$weight_ess,
    tolerance = 1e-12
  )
  expect_identical(diagnose(result)$quality, "sampling-completed")
  history <- proposal_history(result)
  expect_equal(nrow(history$stages), 2L)
  expect_equal(history$initial_covariance_scale, 1)
  expect_true(all(history$stages$proposal_updated))
  expect_true(all(history$stages$covariance_update_valid))
  expect_true(all(nzchar(history$stages$covariance_recovery)))
  expect_true(all(is.finite(history$stages$maximum_normalized_weight)))
  expect_true(all(is.finite(history$stages$weight_entropy)))
  expect_true(all(is.finite(history$stages$entropy_ess)))
  quality <- sampling_diagnostics(result)
  expect_s3_class(quality, "HDELSamplingDiagnostics")
  expect_identical(quality$method, "MAMIS")
  expect_identical(quality$computation_quality, "passed")
  expect_identical(quality$monte_carlo_quality, "passed")
  expect_identical(quality$overall_quality, "passed")
  expect_true(quality$ready)
  expect_true(is.finite(quality$weights$entropy_ess))

  numerically_failed <- result
  numerically_failed@status <- "final_inner_failure"
  numerically_failed@converged <- FALSE
  numerically_failed@diagnostics$quality <- "sampling-failed"
  numerically_failed@diagnostics$sampling_usable <- FALSE
  separated <- sampling_diagnostics(numerically_failed)
  expect_identical(separated$quality, "passed")
  expect_identical(separated$computation_quality, "failed")
  expect_identical(separated$overall_quality, "failed")
  expect_false(separated$ready)
  expect_match(separated$overall_reason, "cannot make that result ready")
})

test_that("MAMIS records persistent degeneracy and covariance recovery", {
  problem <- make_sampling_status_problem()
  set.seed(12005)
  warned <- NULL
  expect_warning(
    warned <- HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        K_iter = 3L, nk0 = 8L, nk_step = 2L, MAX_NT_ITER = 300L,
        mamis_stage_minimum_ess_fraction = 1,
        mamis_degeneracy_patience = 2L,
        mamis_degeneracy_action = "warn",
        mamis_covariance_condition_limit = 1.000001
      ),
      method = "MAMIS"
    ),
    "remained degenerate"
  )

  expect_true(isTRUE(warned$diagnostics$persistent_weight_degeneracy))
  expect_identical(warned$diagnostics$degeneracy_trigger_stage, 2L)
  expect_gte(
    warned$diagnostics$maximum_consecutive_degenerate_stages, 2L
  )
  expect_true(any(
    warned$diagnostics$stage_covariance_eigenvalue_repaired == 1L
  ))
  expect_true(all(warned$diagnostics$stage_covariance_update_valid == 1L))
  expect_true(all(
    warned$diagnostics$stage_covariance_recovery %in%
      c("none", "eigenvalue_floor",
        "eigenvalue_floor+additional_ridge", "additional_ridge",
        "fallback_previous")
  ))
  result <- HDEL:::make_ELresult(warned)
  structural_output <-
    isTRUE(warned$diagnostics$sampler_completed) &&
    isTRUE(warned$diagnostics$final_inner_solver_converged) &&
    isTRUE(warned$diagnostics$final_inner_kkt_passed) &&
    isTRUE(warned$diagnostics$final_inner_domain_valid) &&
    isTRUE(warned$diagnostics$final_target_valid) &&
    isTRUE(warned$diagnostics$weights_finite) &&
    all(is.finite(result@theta)) && all(is.finite(result@lambda))
  expect_identical(
    diagnose(result)$quality,
    if (structural_output) "sampling-warning" else "sampling-failed"
  )
  expect_false(diagnose(result)$sampling_usable)

  # Isolate the warning on a completed fit; the stress case can fail on valid platforms.
  set.seed(19)
  warning_fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 5L, nk_step = 2L, MAX_NT_ITER = 300L
    ),
    method = "MAMIS"
  )
  warning_fit$diagnostics$persistent_weight_degeneracy <- TRUE
  warning_contract <- HDEL:::make_ELresult(warning_fit)
  warning_summary <- diagnose(warning_contract)
  expect_identical(warning_summary$quality, "sampling-warning")
  expect_false(warning_summary$sampling_usable)

  set.seed(12005)
  expect_error(
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        K_iter = 2L, nk0 = 8L, nk_step = 2L, MAX_NT_ITER = 300L,
        mamis_stage_minimum_ess_fraction = 1,
        mamis_degeneracy_patience = 1L,
        mamis_degeneracy_action = "stop"
      ),
      method = "MAMIS"
    ),
    "remained degenerate"
  )
})

test_that("MAMIS covariance recovery covers every fallback branch", {
  recover <- HDEL:::mamis_covariance_recovery_test_bridge
  previous <- diag(c(3, 2))

  unchanged <- recover(diag(c(2, 1)), previous, 1e-8, 1e10)
  expect_identical(unchanged$action, "none")
  expect_true(unchanged$valid)
  expect_false(unchanged$eigenvalue_repair)
  expect_false(unchanged$additional_ridge)
  expect_false(unchanged$fallback_previous)

  floored <- recover(matrix(1, 2, 2), previous, 1e-8, 1e10)
  expect_identical(floored$action, "eigenvalue_floor")
  expect_true(floored$valid)
  expect_true(floored$eigenvalue_repair)
  expect_false(floored$additional_ridge)
  expect_false(floored$fallback_previous)
  expect_silent(chol(floored$covariance))

  ridged <- recover(matrix(1e16, 2, 2), previous, 1, 1e300)
  expect_identical(
    ridged$action, "eigenvalue_floor+additional_ridge"
  )
  expect_true(ridged$valid)
  expect_true(ridged$eigenvalue_repair)
  expect_true(ridged$additional_ridge)
  expect_false(ridged$fallback_previous)
  expect_equal(ridged$ridge_added, 10)
  expect_silent(chol(ridged$covariance))

  fallback <- recover(-diag(2), previous, 1e-8, 1e10)
  expect_identical(fallback$action, "fallback_previous")
  expect_true(fallback$valid)
  expect_false(fallback$eigenvalue_repair)
  expect_false(fallback$additional_ridge)
  expect_true(fallback$fallback_previous)
  expect_equal(fallback$covariance, previous, tolerance = 0)

  invalid_previous <- recover(-diag(2), -diag(2), 1e-8, 1e10)
  expect_identical(invalid_previous$action, "fallback_previous")
  expect_false(invalid_previous$valid)
  expect_true(invalid_previous$fallback_previous)
})

test_that("single sampling fits record and restore RNG provenance", {
  raw <- make_sampling_status_problem()
  moment <- Moment(
    g = function(theta, x) raw$moment(theta),
    x = 0
  )
  problem <- ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0),
    method = "MAMIS", tuning = 0.2
  )
  control <- SolverControl(sampling = list(
    mamis_iterations = 2L,
    initial_batch_size = 5L,
    batch_increment = 2L,
    minimum_ess_fraction = 0
  ))

  set.seed(12006)
  caller_state <- .Random.seed
  first <- psolve(
    problem, control = control, start_strategy = "user", seed = 123L
  )
  expect_identical(.Random.seed, caller_state)
  second <- psolve(
    problem, control = control, start_strategy = "user", seed = 123L
  )
  expect_identical(parameter_draws(first), parameter_draws(second))
  expect_identical(
    importance_weights(first, normalize = FALSE, log = TRUE),
    importance_weights(second, normalize = FALSE, log = TRUE)
  )
  provenance <- diagnostics(first)$rng
  expect_true(provenance$seed_supplied)
  expect_identical(provenance$seed, 123L)
  expect_identical(provenance$rng_kind, unname(RNGkind()))
  expect_true(provenance$exact_state_recorded)
  expect_true(length(provenance$state_before) > 1L)
  expect_true(length(provenance$state_after) > 1L)

  pg_problem <- ELproblem(
    moment, theta0 = c(0, 0), method = "PG", tuning = 0.2, tau = 0.1
  )
  expect_error(psolve(pg_problem, seed = 1L), "only for MH and MAMIS")
})

make_diagnostic_mh_result <- function(draws) {
  draws <- as.matrix(draws)
  if (is.null(rownames(draws))) {
    rownames(draws) <- paste0("theta", seq_len(nrow(draws)))
  }
  new(
    "ELresultMH",
    theta = rowMeans(draws),
    lambda = 0,
    theta_draws = draws,
    method = "MH",
    niter = as.integer(ncol(draws)),
    accept_rio = 0.25,
    status = "completed",
    converged = TRUE,
    diagnostics = list(retained_start_column = 1L)
  )
}

test_that("MH quality diagnostics distinguish one-chain and multi-chain evidence", {
  set.seed(12007)
  fits <- lapply(seq_len(4L), function(i) {
    make_diagnostic_mh_result(matrix(rnorm(2L * 1200L), nrow = 2L))
  })
  one <- sampling_diagnostics(fits[[1L]])
  expect_identical(one$quality, "not-assessed")
  expect_identical(one$computation_quality, "not-assessed")
  expect_identical(one$overall_quality, "not-assessed")
  expect_false(one$ready)
  expect_false(one$convergence_assessed)
  expect_true(all(is.na(one$parameters$rhat)))
  expect_true(all(one$parameters$ess_fraction > 0.5))

  multiple <- sampling_diagnostics(fits[[1L]], chains = fits[-1L])
  expect_true(multiple$convergence_assessed)
  expect_identical(multiple$quality, "passed")
  expect_identical(multiple$monte_carlo_quality, "passed")
  expect_identical(multiple$overall_quality, "not-assessed")
  expect_false(multiple$ready)
  expect_identical(multiple$efficiency, "adequate")
  expect_true(multiple$checks$absolute_ess_passed)
  expect_true(multiple$checks$efficiency_passed)
  expect_true(all(multiple$parameters$rhat <= 1.05))
  expect_equal(
    multiple$parameters$relative_mcse,
    1 / sqrt(multiple$parameters$ess)
  )

  shifted <- fits
  shifted[[4L]]@theta_draws <- shifted[[4L]]@theta_draws + 3
  separated <- sampling_diagnostics(shifted[[1L]], chains = shifted[-1L])
  expect_identical(separated$quality, "warning")
  expect_true(any(separated$parameters$rhat > 1.05))
})

test_that("MH reliability and sampling efficiency are classified separately", {
  set.seed(12008)
  persistent <- lapply(seq_len(4L), function(i) {
    draws <- as.numeric(stats::arima.sim(list(ar = 0.97), n = 4000L))
    make_diagnostic_mh_result(matrix(draws, nrow = 1L))
  })

  diagnostics <- sampling_diagnostics(
    persistent[[1L]], chains = persistent[-1L],
    minimum_ess = 100, minimum_ess_fraction = 0.20
  )

  expect_true(diagnostics$checks$rhat_passed)
  expect_true(diagnostics$checks$absolute_ess_passed)
  expect_false(diagnostics$checks$efficiency_passed)
  expect_identical(diagnostics$quality, "passed")
  expect_identical(diagnostics$efficiency, "low")
  expect_match(diagnostics$reason, "efficiency advisory")

  stricter <- sampling_diagnostics(
    persistent[[1L]], chains = persistent[-1L],
    minimum_ess = 1000, minimum_ess_fraction = 0
  )
  expect_false(stricter$checks$absolute_ess_passed)
  expect_true(stricter$checks$efficiency_passed)
  expect_identical(stricter$quality, "warning")
  expect_identical(stricter$efficiency, "adequate")
})

test_that("MH autocorrelation ESS reacts to persistent chains", {
  set.seed(12009)
  iid <- make_diagnostic_mh_result(matrix(rnorm(2000L), nrow = 1L))
  persistent <- make_diagnostic_mh_result(matrix(
    as.numeric(stats::arima.sim(list(ar = 0.9), n = 2000L)), nrow = 1L
  ))
  iid_quality <- sampling_diagnostics(iid)
  persistent_quality <- sampling_diagnostics(persistent)
  expect_gt(
    iid_quality$parameters$ess,
    5 * persistent_quality$parameters$ess
  )
  expect_gt(persistent_quality$parameters$lag1_autocorrelation, 0.8)
})

test_that("MAMIS preserves covariance semantics when df is user-specified", {
  problem <- make_sampling_status_problem()
  set.seed(12010)
  fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 5L, nk_step = 2L, df = 5,
      MAX_NT_ITER = 300L
    ),
    method = "MAMIS"
  )
  result <- HDEL:::make_ELresult(fit)
  history <- proposal_history(result)
  expect_equal(history$degrees_of_freedom, 5)
  expect_equal(history$covariance_to_scale_factor, 3 / 5)
  expect_identical(history$covariance_definition, "covariance")
  expect_true(all(history$stages$covariance_min_eigenvalue > 0))
  expect_true(all(is.finite(history$stages$covariance_condition)))
})

test_that("seeded MH and MAMIS computations are reproducible", {
  problem <- make_sampling_status_problem()
  run_mh <- function() {
    set.seed(12002)
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(iter_sl = 12L, burn_in = 6L, MAX_NT_ITER = 300L),
      method = "MH"
    )
  }
  run_mamis <- function() {
    set.seed(12003)
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        K_iter = 2L, nk0 = 4L, nk_step = 2L, MAX_NT_ITER = 300L
      ),
      method = "MAMIS"
    )
  }

  mh1 <- run_mh()
  mh2 <- run_mh()
  mamis1 <- run_mamis()
  mamis2 <- run_mamis()
  expect_identical(mh1$beta_draws, mh2$beta_draws)
  expect_identical(mh1$beta_est, mh2$beta_est)
  expect_identical(mamis1$beta_draws, mamis2$beta_draws)
  expect_identical(mamis1$weights, mamis2$weights)
})

test_that("an explicit zero MH warmup is not replaced by an automatic half", {
  problem <- make_sampling_status_problem()
  set.seed(12011)
  fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(iter_sl = 8L, burn_in = 0L, MAX_NT_ITER = 300L),
    method = "MH"
  )

  expect_identical(fit$diagnostics$warmup_iterations, 0L)
  expect_identical(fit$diagnostics$sampling_iterations, 8L)
  expect_identical(fit$diagnostics$retained_start_column, 2L)
  expect_identical(fit$diagnostics$retained_draws, 8L)
})

test_that("MH thinning changes retention without changing the Markov chain", {
  problem <- make_sampling_status_problem()
  run <- function(thinning) {
    set.seed(12012)
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        iter_sl = 20L, burn_in = 10L, mh_thinning = thinning,
        MAX_NT_ITER = 300L
      ),
      method = "MH"
    )
  }
  unthinned <- run(1L)
  thinned <- run(2L)
  expect_identical(unthinned$beta_draws, thinned$beta_draws)
  expect_identical(as.integer(thinned$diagnostics$retained_columns),
                   c(13L, 15L, 17L, 19L, 21L))
  expect_identical(thinned$diagnostics$retained_draws, 5L)
  expect_identical(thinned$diagnostics$mh_thinning, 2L)

  result <- HDEL:::make_ELresult(thinned)
  retained <- parameter_draws(result)
  expect_identical(retained, thinned$beta_draws[, c(13L, 15L, 17L, 19L, 21L),
                                                drop = FALSE])
  expect_equal(drop(thinned$beta_est), rowMeans(retained), tolerance = 1e-14)
})

test_that("log-scale custom priors do not underflow before MH ratios", {
  problem <- make_sampling_status_problem()
  prior <- Prior(
    density = function(theta) -1000 - sum(theta^2) / 2,
    dim = 2,
    log = TRUE
  )
  set.seed(12013)
  fit <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(iter_sl = 8L, burn_in = 4L, MAX_NT_ITER = 300L),
    prior_conf = prior,
    method = "MH"
  )

  expect_identical(fit$status, "completed")
  expect_true(all(is.finite(fit$beta_draws)))
})

test_that("MAMIS is invariant to additive log-prior constants", {
  problem <- make_sampling_status_problem()
  base_prior <- Prior(
    density = function(theta) -sum(theta^2) / 2,
    dim = 2,
    log = TRUE
  )
  shifted_prior <- Prior(
    density = function(theta) -1000 - sum(theta^2) / 2,
    dim = 2,
    log = TRUE
  )
  run <- function(prior) {
    set.seed(12014)
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        K_iter = 2L, nk0 = 5L, nk_step = 2L, MAX_NT_ITER = 300L
      ),
      prior_conf = prior,
      method = "MAMIS"
    )
  }
  base <- run(base_prior)
  shifted <- run(shifted_prior)

  expect_identical(base$status, "completed")
  expect_identical(shifted$status, "completed")
  expect_equal(base$beta_est, shifted$beta_est, tolerance = 1e-10)
  expect_equal(
    base$weights / sum(base$weights),
    shifted$weights / sum(shifted$weights),
    tolerance = 1e-10
  )
  expect_equal(
    exp(base$log_weights - max(base$log_weights)),
    base$weights,
    tolerance = 1e-12
  )
  expect_equal(
    drop(base$log_weights - shifted$log_weights),
    rep(1000, length(base$log_weights)),
    tolerance = 1e-10
  )
  base_result <- HDEL:::make_ELresult(base)
  shifted_result <- HDEL:::make_ELresult(shifted)
  expect_equal(
    importance_weights(base_result, log = TRUE),
    importance_weights(shifted_result, log = TRUE),
    tolerance = 1e-10
  )
})

test_that("MAMIS target evaluation does not threshold multipliers separately", {
  problem <- make_sampling_status_problem()
  run <- function(lambda_threshold) {
    set.seed(12015)
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(
        K_iter = 2L, nk0 = 5L, nk_step = 2L,
        lam_thresh = lambda_threshold, MAX_NT_ITER = 300L
      ),
      method = "MAMIS"
    )
  }
  fine <- run(1e-12)
  coarse <- run(1)

  expect_identical(fine$beta_draws, coarse$beta_draws)
  expect_identical(fine$weights, coarse$weights)
  expect_identical(fine$beta_est, coarse$beta_est)
})

test_that("sampling warning thresholds do not change MH draws", {
  problem <- make_sampling_status_problem()
  set.seed(12016)
  raw <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(iter_sl = 20L, burn_in = 10L, MAX_NT_ITER = 300L),
    method = "MH"
  )
  broad <- HDEL:::make_ELresult(raw, control = SolverControl())
  narrow <- HDEL:::make_ELresult(
    raw,
    control = SolverControl(sampling = list(
      acceptance_rate_range = c(0.99, 1)
    ))
  )

  expect_identical(broad@theta_draws, narrow@theta_draws)
  expect_identical(diagnose(broad)$quality, "sampling-completed")
  expect_identical(diagnose(narrow)$quality, "sampling-warning")
  expect_false(diagnose(narrow)$sampling_usable)
})

test_that("user proposal scales reach both sampling backends", {
  problem <- make_sampling_status_problem()
  set.seed(12017)
  mh <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      iter_sl = 12L, burn_in = 6L, mh_proposal_scale = 0.025,
      MAX_NT_ITER = 300L
    ),
    method = "MH"
  )
  set.seed(12018)
  mamis <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 5L, nk_step = 2L,
      mamis_initial_covariance_scale = 0.4,
      MAX_NT_ITER = 300L
    ),
    method = "MAMIS"
  )

  expect_equal(mh$diagnostics$initial_proposal_scale, 0.025)
  expect_identical(mh$diagnostics$proposal_scale_source, "user")
  expect_equal(mamis$diagnostics$initial_covariance_scale, 0.4)
  expect_equal(
    mamis$diagnostics$proposal_covariances[, , 1L], diag(2) * 0.4,
    tolerance = 1e-15
  )
})

test_that("non-finite proposal moments are rejected and counted", {
  n <- 20L
  x <- matrix(stats::rnorm(n * 4L), nrow = n)
  guarded_moment <- function(theta) {
    if (any(abs(theta) > 0.01)) {
      return(matrix(NaN, nrow = n, ncol = 4L))
    }
    cbind(
      x[, 1L] - theta[1L], x[, 2L] - theta[2L],
      x[, 3L] - theta[1L], x[, 4L] - theta[2L]
    )
  }

  set.seed(12019)
  mh <- HDEL:::beta_solver(
    c(0, 0), guarded_moment, nu = 0.2, tau = 0,
    opt_list = list(
      iter_sl = 12L, burn_in = 6L, mh_proposal_scale = 1,
      MAX_NT_ITER = 300L
    ),
    method = "MH"
  )
  set.seed(12020)
  mamis <- HDEL:::beta_solver(
    c(0, 0), guarded_moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 5L, nk_step = 2L,
      MAX_NT_ITER = 300L
    ),
    method = "MAMIS"
  )

  expect_gt(mh$diagnostics$invalid_moment_evaluations, 0L)
  expect_identical(mh$status, "completed")
  expect_gt(mamis$diagnostics$invalid_moment_evaluations, 0L)
  expect_identical(mamis$status, "invalid_importance_weights")
})

test_that("zero-support priors produce explicit sampling failures", {
  problem <- make_sampling_status_problem()
  zero_prior <- Prior(
    density = function(theta) -Inf,
    dim = 2,
    log = TRUE
  )
  set.seed(12021)
  mamis <- HDEL:::beta_solver(
    problem$initial, problem$moment, nu = 0.2, tau = 0,
    opt_list = list(
      K_iter = 2L, nk0 = 4L, nk_step = 2L, MAX_NT_ITER = 300L
    ),
    prior_conf = zero_prior,
    method = "MAMIS"
  )
  result <- HDEL:::make_ELresult(mamis)

  expect_identical(mamis$status, "invalid_importance_weights")
  expect_false(mamis$diagnostics$weights_finite)
  expect_identical(diagnose(result)$quality, "sampling-failed")
  expect_error(importance_weights(result), "cannot be normalized")
  expect_true(all(is.infinite(importance_weights(
    result, normalize = FALSE, log = TRUE
  ))))
  expect_error(
    importance_weights(result, normalize = TRUE, log = TRUE),
    "cannot be normalized"
  )

  expect_error(
    HDEL:::beta_solver(
      problem$initial, problem$moment, nu = 0.2, tau = 0,
      opt_list = list(iter_sl = 4L, burn_in = 2L, MAX_NT_ITER = 300L),
      prior_conf = zero_prior,
      method = "MH"
    ),
    "zero or invalid prior density"
  )
})
