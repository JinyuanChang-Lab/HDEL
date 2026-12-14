make_diagnostic_fit <- function(status = "max_iterations",
                                converged = FALSE,
                                full_stationarity = TRUE) {
  new(
    "ELresultOPTIM",
    theta = c(signal = 1, near_zero = 5e-7, negative = -0.2),
    lambda = c(0, 2e-5, -0.4, 1e-8),
    theta_draws = matrix(numeric(0), 0, 0),
    method = "PG",
    niter = 25L,
    status = status,
    converged = converged,
    diagnostics = list(
      status = status,
      converged = converged,
      inner_solver_converged = TRUE,
      inner_kkt_passed = TRUE,
      inner_kkt_residual = 2e-6,
      inner_kkt_threshold = 1e-4,
      inner_status = "converged",
      inner_core_status = "converged",
      inner_route_stage = "primary",
      inner_fallback_used = FALSE,
      inner_unbounded = FALSE,
      inner_work_limit_reached = FALSE,
      inner_call_limit_reached = FALSE,
      inner_calls = 31L,
      inner_warm_start_uses = 12L,
      inner_unbounded_failures = 0L,
      inner_work_limit_failures = 0L,
      outer_stationarity_passed = converged,
      full_stationarity_assessed = full_stationarity,
      outer_stationarity_residual = if (converged) 5e-5 else 2e-3,
      outer_stationarity_threshold = 1e-4,
      parameter_projection_residual = 0,
      control = list(
        inner = list(lambda_threshold = 1e-6),
        outer = list(
          zero_tolerance = 1e-6,
          approximate_stationarity_factor = 50
        )
      )
    ),
    losses = c(1, 0.95)
  )
}

test_that("support extraction uses numerical support tolerances", {
  fit <- make_diagnostic_fit()
  expect_identical(selected_parameters(fit), c(1L, 3L))
  expect_identical(selected_moments(fit), c(2L, 3L))
  expect_identical(selected_parameters(fit, tolerance = 0.5), 1L)
  expect_identical(selected_moments(fit, tolerance = 0.5), integer(0))
  expect_error(selected_parameters(fit, -1), "non-negative")
})

test_that("diagnose separates status, checks, work, and guidance", {
  fit <- make_diagnostic_fit()
  report <- diagnose(fit)

  expect_s3_class(report, "HDELDiagnosticSummary")
  expect_identical(report$status, "max_iterations")
  expect_false(report$usable)
  expect_identical(report$quality, "balanced-approximate")
  expect_true(report$balanced_approximate)
  expect_true("outer stationarity" %in% report$failed_checks)
  expect_equal(unname(report$work["inner calls"]), 31)
  expect_match(report$guidance, "outer iteration budget")
  expect_output(print(report), "HDEL Diagnostic Summary")
})

test_that("certified unboundedness is not described as a budget failure", {
  fit <- make_diagnostic_fit(
    status = "initial_inner_unbounded", converged = FALSE
  )
  fit@diagnostics$inner_solver_converged <- FALSE
  fit@diagnostics$inner_kkt_passed <- FALSE
  fit@diagnostics$inner_unbounded <- TRUE
  report <- diagnose(fit)

  expect_false(report$usable)
  expect_identical(report$quality, "failed")
  expect_match(report$guidance, "positive unboundedness certificate")
  expect_match(report$guidance, "not a remedy")
})

test_that("summary reports estimates and numerical status without standard errors", {
  fit <- make_diagnostic_fit(status = "converged", converged = TRUE)
  out <- summary(fit)

  expect_s3_class(out, "summary.HDELresult")
  expect_identical(coef(fit), fit@theta)
  expect_named(out$estimates, c("term", "estimate", "selected"))
  expect_true(out$diagnostics$usable)
  expect_identical(out$diagnostics$quality, "strict-certified")
  expect_output(print(out, max_coefficients = 2L), "first 2")
  expect_false(any(tolower(names(out$estimates)) %in%
                     c("se", "std.error", "standard_error", "standard error")))
})

test_that("legacy convergence is not a strict stationarity certificate", {
  fit <- make_diagnostic_fit(
    status = "legacy_parameter_change", converged = TRUE,
    full_stationarity = FALSE
  )
  fit@method <- "OPTIM"
  report <- diagnose(fit)

  expect_false(report$usable)
  expect_identical(report$quality, "not-assessed")
  expect_match(report$guidance, "full outer stationarity")
})

test_that("a certified line-search stall is a balanced approximation", {
  fit <- make_diagnostic_fit(status = "line_search_failed", converged = FALSE)
  report <- diagnose(fit)

  expect_identical(report$quality, "balanced-approximate")
  expect_true(report$balanced_approximate)
  expect_match(report$quality_reason, "numerically stalled line search")
})

test_that("a distant line-search failure remains failed", {
  fit <- make_diagnostic_fit(status = "line_search_failed", converged = FALSE)
  fit@diagnostics$outer_stationarity_residual <- 0.1
  report <- diagnose(fit)

  expect_identical(report$quality, "failed")
  expect_false(report$balanced_approximate)
})
