make_summary_mh <- function(seed = 1L, shift = 0) {
  set.seed(seed)
  draws <- rbind(
    mu = stats::rnorm(120L, shift, 0.3),
    slope = stats::rnorm(120L, -shift, 0.2)
  )
  new(
    "ELresultMH",
    theta = rowMeans(draws[, 21:120, drop = FALSE]),
    lambda = 0,
    theta_draws = draws,
    method = "MH",
    niter = 119L,
    accept_rio = 0.3,
    status = "completed",
    converged = TRUE,
    diagnostics = list(
      quality = "sampling-completed",
      sampling_usable = TRUE,
      retained_columns = 21:120,
      warmup_iterations = 20L,
      sampling_acceptance_ratio = 0.3,
      acceptance_ratio = 0.3,
      proposal_scale_history = rep(0.05, 120L),
      accepted_history = rep(c(TRUE, FALSE), 60L)
    )
  )
}

make_summary_mamis <- function(seed = 1L, shift = 0,
                               valid_weights = TRUE) {
  set.seed(seed)
  draws <- rbind(
    mu = stats::rnorm(40L, shift, 0.4),
    slope = stats::rnorm(40L, -shift, 0.25)
  )
  weights <- if (valid_weights) seq_len(40L) else rep(0, 40L)
  normalized <- if (valid_weights) weights / sum(weights) else rep(NA_real_, 40L)
  estimate <- if (valid_weights) {
    drop(draws %*% normalized)
  } else {
    c(NA_real_, NA_real_)
  }
  covariance <- array(0, dim = c(2L, 2L, 3L))
  covariance[, , 1L] <- diag(2L)
  covariance[, , 2L] <- diag(c(0.8, 0.7))
  covariance[, , 3L] <- diag(c(0.6, 0.5))
  quality <- if (valid_weights) "sampling-completed" else "sampling-failed"
  new(
    "ELresultMAMIS",
    theta = setNames(estimate, c("mu", "slope")),
    lambda = if (valid_weights) 0 else NA_real_,
    theta_draws = draws,
    method = "MAMIS",
    niter = 40L,
    weights = weights,
    status = if (valid_weights) "completed" else "invalid_importance_weights",
    converged = valid_weights,
    diagnostics = list(
      quality = quality,
      sampling_usable = valid_weights,
      stage_draws = c(20L, 20L),
      stage_weight_ess = c(12, 18),
      stage_positive_weights = if (valid_weights) c(20L, 20L) else c(0L, 0L),
      stage_inner_failures = c(0L, 0L),
      stage_domain_rejections = c(0L, 0L),
      stage_weights_valid = if (valid_weights) c(1L, 1L) else c(0L, 0L),
      stage_update_applied = if (valid_weights) c(1L, 1L) else c(0L, 0L),
      stage_covariance_min_eigenvalue = c(0.7, 0.5),
      stage_covariance_condition = c(1.2, 1.2),
      stage_seconds = c(0.1, 0.1),
      proposal_means = matrix(
        c(0, 0, 0.1, -0.1, 0.2, -0.15), nrow = 2L,
        dimnames = list(c("mu", "slope"), NULL)
      ),
      proposal_covariances = covariance
    )
  )
}

without_sampling_check_time <- function(x) {
  if (is.list(x$parallel)) x$parallel$elapsed_seconds <- NULL
  if (is.list(x$diagnostics)) {
    x$diagnostics <- without_sampling_check_time(x$diagnostics)
  }
  if (is.list(x$sampling)) x$sampling <- without_sampling_check_time(x$sampling)
  x
}

test_that("single MH and MAMIS use one sampling-summary schema", {
  mh <- sampling_summary(
    make_summary_mh(), probabilities = c(0.1, 0.9), minimum_ess = 1
  )
  mamis <- sampling_summary(
    make_summary_mamis(), probabilities = c(0.1, 0.9),
    minimum_ess_fraction = 0
  )

  expect_s3_class(mh, "HDELSamplingSummary")
  expect_s3_class(mamis, "HDELSamplingSummary")
  expect_identical(names(mh$parameters), names(mamis$parameters))
  expect_identical(
    names(mh$parameters),
    c("parameter", "estimate", "dispersion", "quantile_lower",
      "quantile_upper", "ess", "rhat", "replicates", "basis")
  )
  expect_identical(mh$probabilities, c(0.1, 0.9))
  expect_match(mh$interval_label, "not confidence intervals")
  expect_true(all(mh$parameters$quantile_lower <=
                    mh$parameters$quantile_upper))
  expect_true(all(mamis$parameters$quantile_lower <=
                    mamis$parameters$quantile_upper))
  expect_true(all(is.finite(mamis$parameters$dispersion)))
  expect_true(all(mamis$parameters$ess > 0))
  expect_true(any(grepl("mh_chains", mh$guidance$action, fixed = TRUE)))
  expect_output(print(mamis), "not confidence intervals")
})

test_that("default single-fit summaries defer Monte Carlo work", {
  fits <- list(make_summary_mh(), make_summary_mamis())
  original <- HDEL:::.single_sampling_fields
  calls <- 0L
  local_mocked_bindings(.single_sampling_fields = function(object) {
    calls <<- calls + 1L
    original(object)
  }, .package = "HDEL")

  for (i in seq_along(fits)) {
    fit <- fits[[i]]
    method <- fit@method
    preview <- summary(fit)
    expect_output(print(preview), "Use sampling_summary")
    expect_identical(preview$method, method)
    expect_identical(preview[["method"]], method)
    expect_identical(preview["method"], list(method = method))
    expect_identical(preview[[1L]], method)
    expect_equal(nrow(preview$estimates), length(coef(fit)))
    expect_identical(calls, i - 1L)

    report <- sampling_summary(fit)
    evaluated <- preview[["sampling"]]
    expect_identical(without_sampling_check_time(evaluated),
                     without_sampling_check_time(report))
    expect_identical(preview$sampling, evaluated)
    expect_identical(preview["sampling"], list(sampling = evaluated))
    expect_identical(as.list(preview)$sampling, evaluated)
    expect_identical(calls, i)
    expect_null(attr(preview, ".hdel_summary")$object)

    detailed <- summary(fit, probabilities = c(0.1, 0.9))
    expect_identical(
      without_sampling_check_time(detailed$sampling),
      without_sampling_check_time(sampling_summary(fit, probabilities = c(0.1, 0.9)))
    )
    expect_output(print(detailed), "Sampling parameter summary")
  }
})

test_that("MH and MAMIS collections expose common summaries", {
  mh_fits <- list(run1 = make_summary_mh(1L),
                  run2 = make_summary_mh(2L, 0.05))
  mh_records <- data.frame(
    chain = 1:2, seed = c(1L, 2L), status = rep("completed", 2L),
    quality = rep("sampling-completed", 2L), usable = rep(TRUE, 2L),
    error = rep("", 2L), stringsAsFactors = FALSE
  )
  mh_collection <- new(
    "ELresultMHChains", chains = mh_fits, seeds = c(1L, 2L),
    initial_values = matrix(
      0, 2L, 2L, dimnames = list(c("mu", "slope"), NULL)
    ),
    records = mh_records, status = "completed", diagnostics = list()
  )

  mamis_fits <- list(run1 = make_summary_mamis(1L),
                     run2 = make_summary_mamis(2L, 0.1))
  mamis_records <- data.frame(
    run = 1:2, seed = c(3L, 4L), status = rep("completed", 2L),
    quality = rep("sampling-completed", 2L), usable = rep(TRUE, 2L),
    ess = vapply(mamis_fits, effective_sample_size, numeric(1)),
    ess_fraction = vapply(mamis_fits, effective_sample_size, numeric(1)) / 40,
    maximum_normalized_weight = vapply(
      mamis_fits, function(fit) max(importance_weights(fit)), numeric(1)
    ),
    error = rep("", 2L), stringsAsFactors = FALSE
  )
  mamis_collection <- new(
    "ELresultMAMISRuns", runs = mamis_fits, seeds = c(3L, 4L),
    initial_values = matrix(
      0, 2L, 2L, dimnames = list(c("mu", "slope"), NULL)
    ),
    records = mamis_records, status = "completed", diagnostics = list()
  )

  mh <- sampling_summary(
    mh_collection, rhat_threshold = 10, minimum_ess = 1,
    minimum_ess_fraction = 0
  )
  mamis <- sampling_summary(
    mamis_collection, minimum_ess_fraction = 0
  )
  expect_identical(mh$result_type, "chain collection")
  expect_identical(mamis$result_type, "run collection")
  expect_true(all(mh$parameters$replicates == 2L))
  expect_true(all(mamis$parameters$replicates == 2L))
  expect_true(all(is.finite(mh$parameters$rhat)))
  expect_true(all(is.na(mamis$parameters$rhat)))
  expect_true(any(grepl(
    "descriptive", mamis$guidance$issue, ignore.case = TRUE
  )))
  expect_s3_class(summary(mh_collection, minimum_ess = 1)$sampling,
                  "HDELSamplingSummary")
  expect_s3_class(summary(mamis_collection)$sampling,
                  "HDELSamplingSummary")

  original <- HDEL:::.collection_sampling_fields
  calls <- 0L
  local_mocked_bindings(.collection_sampling_fields = function(object, ...) {
    calls <<- calls + 1L
    original(object, ...)
  }, .package = "HDEL")
  collections <- list(mh_collection, mamis_collection)
  for (i in seq_along(collections)) {
    fit <- collections[[i]]
    preview <- summary(fit)
    expect_output(print(preview), "completed (chains|runs): 2 of 2")
    expect_identical(preview$status, "completed")
    expect_identical(preview[["records"]], fit@records)
    expect_identical(calls, 2L * (i - 1L))

    report <- sampling_summary(fit)
    expect_identical(preview$ready, report$ready)
    expect_identical(without_sampling_check_time(preview$sampling),
                     without_sampling_check_time(report))
    expect_identical(preview[["diagnostics"]], preview$sampling$diagnostics)
    expect_identical(calls, 2L * i - 1L)
    detailed <- summary(fit, probabilities = c(0.025, 0.975))
    expect_identical(without_sampling_check_time(as.list(preview)),
                     without_sampling_check_time(unclass(detailed)))
  }
  mh_collection@records$quality[1L] <- "sampling-warning"
  expect_output(print(summary(mh_collection)), "sampling-warning")
  expect_identical(calls, 4L)
})

test_that("invalid MAMIS weights return inspectable diagnostics and guidance", {
  failed <- make_summary_mamis(valid_weights = FALSE)
  report <- sampling_diagnostics(failed)
  out <- sampling_summary(failed)

  expect_s3_class(report, "HDELSamplingDiagnostics")
  expect_identical(report$monte_carlo_quality, "not-assessed")
  expect_identical(report$overall_quality, "failed")
  expect_false(report$ready)
  expect_true(all(is.na(report$weights$ess)))
  expect_true(all(is.na(out$parameters$dispersion)))
  expect_true(any(out$guidance$level == "error"))
  expect_match(paste(out$guidance$issue, collapse = " "), "weights")
  expect_s3_class(summary(failed)$sampling, "HDELSamplingSummary")
})

test_that("sampling_summary validates empirical quantile probabilities", {
  fit <- make_summary_mh()
  expect_error(sampling_summary(fit, c(0, 0.9)), "0 < lower")
  expect_error(sampling_summary(fit, c(0.9, 0.1)), "0 < lower")
  expect_error(sampling_summary(fit, c(0.1, NA_real_)), "0 < lower")
})
