.result_contract <- function(lst, method, control = NULL, adapter = NULL) {
  backend_diagnostics <- lst$diagnostics %||% list()
  status <- as.character(
    lst$status %||% backend_diagnostics$status %||%
      if (method %in% c("MH", "MAMIS")) "completed" else "not_assessed"
  )
  converged <- lst$converged %||% backend_diagnostics$converged %||% NA
  converged <- as.logical(converged)[1L]

  metadata <- list(
    contract_version = "1.0",
    method = method,
    status = status,
    converged = converged
  )
  if (!is.null(control)) {
    metadata$control <- .control_summary(control)
  }
  if (!is.null(adapter)) {
    metadata$profile <- .adapter_summary(adapter)
  }
  diagnostics <- utils::modifyList(metadata, backend_diagnostics)
  diagnostics$status <- status
  diagnostics$converged <- converged
  if (is.null(backend_diagnostics$quality)) {
    quality <- if (method %in% c("MH", "MAMIS")) {
      .sampling_quality_contract(
        method = method,
        diagnostics = diagnostics,
        parameter = as.numeric(lst$beta_est %||% numeric(0)),
        lambda = as.numeric(lst$lambda %||% numeric(0))
      )
    } else {
      .optimizer_quality(
        method = method,
        status = status,
        converged = converged,
        diagnostics = diagnostics,
        parameter = as.numeric(lst$theta %||% numeric(0)),
        lambda = as.numeric(lst$lambda %||% numeric(0)),
        objective_path = as.numeric(lst$val_iter %||% numeric(0))
      )
    }
    diagnostics$quality <- quality$level
    diagnostics$quality_reason <- quality$reason
    if (!is.null(quality$fields)) {
      diagnostics <- utils::modifyList(diagnostics, quality$fields)
    }
  }

  list(status = status, converged = converged, diagnostics = diagnostics)
}

#' Status and diagnostics for HDEL results
#'
#' `fit_status()` returns the terminal status code. `diagnostics()` returns the
#' complete machine-readable diagnostic list. `diagnose()` produces a compact
#' user-facing summary that separates convergence checks, work counts, recovery
#' information, and status-specific guidance. A positive inner unboundedness
#' certificate is reported as a structural failure and is never presented as a
#' numerical convergence failure that can be repaired by increasing budgets.
#' Optimization results with a complete certificate are labelled
#' `"strict-certified"`. A safe work-limit termination or numerically stalled
#' line search with valid inner KKT, monotone objective descent, valid
#' projection, and a controlled outer residual is labelled
#' `"balanced-approximate"`; it remains `usable = FALSE` for procedures
#' requiring strict certification. Unsafe or insufficient optimization
#' records are labelled `"failed"`. Sampling computations are
#' labelled `"sampling-completed"`, `"sampling-warning"`, or
#' `"sampling-failed"` using method-specific stability diagnostics. These
#' computation labels require a valid final multiplier KKT certificate,
#' parameter-domain check, and finite sampling target; they do not claim
#' Markov-chain convergence or validate the statistical target. The legacy optimizer remains
#' `"not-assessed"`.
#'
#' @param object An HDEL estimation, inference, or testing result.
#' @param ... Reserved for future diagnostic display controls.
#' @return `fit_status()` returns one character value, `diagnostics()` returns a
#'   named list, and `diagnose()` returns an `HDELDiagnosticSummary` object.
#' @details Legacy `OPTIM` reports its parameter-change status separately and
#'   sets `full_stationarity_assessed = FALSE`. It is therefore not marked as
#'   ready for strict inference by `diagnose()` unless a downstream procedure
#'   explicitly allows the compatibility route.
#'   For MAMIS, final weight entropy, entropy-based effective sample size, and
#'   maximum normalized weight are computed from the stored weights when
#'   requested through `diagnostics()`.
#' @md
#' @rdname result-diagnostics
#' @export
setMethod("fit_status", "ELresult", function(object) object@status)

#' @rdname result-diagnostics
#' @export
setMethod("diagnostics", "ELresult", function(object) object@diagnostics)

.mamis_weight_shape <- function(weights) {
  if (!length(weights) || any(!is.finite(weights) | weights < 0)) {
    return(list(weight_entropy = NA_real_, entropy_ess = NA_real_,
                maximum_normalized_weight = NA_real_))
  }
  total <- sum(weights)
  if (!is.finite(total) || total <= 0) {
    return(list(weight_entropy = NA_real_, entropy_ess = NA_real_,
                maximum_normalized_weight = NA_real_))
  }
  normalized <- weights[weights > 0] / total
  normalized <- normalized[normalized > 0]
  entropy <- -sum(normalized * log(normalized))
  list(weight_entropy = entropy, entropy_ess = exp(entropy),
       maximum_normalized_weight = max(normalized))
}

#' @rdname result-diagnostics
#' @export
setMethod("diagnostics", "ELresultMAMIS", function(object) {
  stored <- object@diagnostics
  fields <- c("weight_entropy", "entropy_ess", "maximum_normalized_weight")
  missing <- setdiff(fields, names(stored))
  if (length(missing)) {
    stored[missing] <- .mamis_weight_shape(object@weights)[missing]
  }
  stored
})

.diagnostic_number <- function(value) {
  if (is.null(value) || !length(value)) return(NA_real_)
  value <- suppressWarnings(as.numeric(value)[1L])
  if (length(value) && is.finite(value)) value else NA_real_
}

.diagnostic_max_number <- function(value) {
  value <- suppressWarnings(as.numeric(value))
  value <- value[is.finite(value)]
  if (length(value)) max(value) else NA_real_
}

.diagnostic_logical <- function(value) {
  if (is.null(value) || !length(value) || is.na(value[1L])) return(NA)
  as.logical(value)[1L]
}

.sampling_quality_contract <- function(method, diagnostics,
                                       parameter, lambda) {
  if (is.null(diagnostics$sampling_contract_version)) {
    return(list(
      level = "not-assessed",
      reason = "This sampling result predates the sampling diagnostic contract."
    ))
  }
  sampling_control <- diagnostics$control$sampling %||% list()
  acceptance_range <- sampling_control$acceptance_rate_range %||%
    c(0.05, 0.80)
  minimum_ess <- sampling_control$minimum_ess_fraction %||% 0.05
  maximum_failures <-
    sampling_control$maximum_inner_failure_fraction %||% 0.10

  inner_calls <- .diagnostic_number(diagnostics$inner_calls)
  inner_failures <- .diagnostic_number(diagnostics$inner_solver_failures)
  failure_fraction <- if (is.finite(inner_calls) && inner_calls > 0 &&
                          is.finite(inner_failures)) {
    inner_failures / inner_calls
  } else {
    NA_real_
  }
  failure_passed <- is.finite(failure_fraction) &&
    failure_fraction <= maximum_failures
  completed <- isTRUE(diagnostics$sampler_completed)
  final_inner <- isTRUE(diagnostics$final_inner_solver_converged)
  final_kkt <- if (is.null(diagnostics$final_inner_kkt_passed)) {
    final_inner
  } else {
    isTRUE(diagnostics$final_inner_kkt_passed)
  }
  final_domain <- if (is.null(diagnostics$final_inner_domain_valid)) {
    final_inner
  } else {
    isTRUE(diagnostics$final_inner_domain_valid)
  }
  final_target <- if (is.null(diagnostics$final_target_valid)) {
    TRUE
  } else {
    isTRUE(diagnostics$final_target_valid)
  }
  finite_endpoint <- .finite_numeric_vector(parameter) &&
    .finite_numeric_vector(lambda)

  fields <- list(
    sampling_convergence_assessed = FALSE,
    sampling_usable = FALSE,
    final_inner_kkt_passed = final_kkt,
    final_inner_domain_valid = final_domain,
    final_target_valid = final_target,
    inner_failure_fraction = failure_fraction,
    inner_failure_fraction_passed = failure_passed,
    inner_failure_fraction_threshold = maximum_failures
  )
  warning_flags <- character(0)

  if (identical(method, "MH")) {
    rate <- .diagnostic_number(diagnostics$sampling_acceptance_ratio)
    if (!is.finite(rate)) {
      rate <- .diagnostic_number(diagnostics$acceptance_ratio)
    }
    rate_passed <- is.finite(rate) && rate >= acceptance_range[1L] &&
      rate <= acceptance_range[2L]
    fields$sampling_acceptance_rate <- rate
    fields$sampling_acceptance_range <- acceptance_range
    fields$sampling_acceptance_passed <- rate_passed
    if (!rate_passed) warning_flags <- c(warning_flags, "acceptance rate")
  } else {
    weights_passed <- isTRUE(diagnostics$weights_finite)
    ess_fraction <- .diagnostic_number(diagnostics$ess_fraction)
    ess_passed <- is.finite(ess_fraction) && ess_fraction >= minimum_ess
    persistent_degeneracy <-
      isTRUE(diagnostics$persistent_weight_degeneracy)
    fields$sampling_weights_passed <- weights_passed
    fields$sampling_ess_fraction <- ess_fraction
    fields$sampling_ess_threshold <- minimum_ess
    fields$sampling_ess_passed <- ess_passed
    fields$sampling_persistent_weight_degeneracy <- persistent_degeneracy
    if (!weights_passed) warning_flags <- c(warning_flags, "importance weights")
    if (!ess_passed) warning_flags <- c(warning_flags, "effective sample size")
    if (persistent_degeneracy) {
      warning_flags <- c(warning_flags, "persistent stagewise weight degeneracy")
    }
  }
  if (!failure_passed) warning_flags <- c(warning_flags, "inner failure rate")

  structural <- completed && final_inner && final_kkt && final_domain &&
    final_target && finite_endpoint &&
    (identical(method, "MH") || isTRUE(fields$sampling_weights_passed))
  if (!structural) {
    level <- "sampling-failed"
    reason <- paste(
      "The sampler did not return a finite endpoint with a valid final",
      "multiplier KKT certificate, sampling target, and method-specific output."
    )
  } else if (length(warning_flags)) {
    level <- "sampling-warning"
    reason <- paste0(
      "The computation completed, but the following broad diagnostic gate(s) ",
      "did not pass: ", paste(unique(warning_flags), collapse = ", "), "."
    )
  } else {
    level <- "sampling-completed"
    fields$sampling_usable <- TRUE
    reason <- paste(
      "The computation and broad stability diagnostics completed; this is",
      "not a certificate of chain convergence or target validity."
    )
  }
  list(level = level, reason = reason, fields = fields)
}

.finite_numeric_vector <- function(value) {
  is.numeric(value) && length(value) > 0L && all(is.finite(value))
}

.objective_path_monotone <- function(value) {
  if (!is.numeric(value) || length(value) < 2L || any(!is.finite(value))) {
    return(FALSE)
  }
  changes <- diff(as.numeric(value))
  tolerances <- 1e-8 * pmax(1, abs(head(as.numeric(value), -1L)))
  all(changes <= tolerances)
}

.optimizer_quality <- function(method, status, converged, diagnostics,
                               parameter, lambda, objective_path) {
  if (!method %in% c("PG", "MISSPEC")) {
    return(list(
      level = "not-assessed",
      reason = "This backend does not yet provide the full optimization certificate."
    ))
  }

  finite_solution <- .finite_numeric_vector(parameter) &&
    .finite_numeric_vector(lambda)
  checks <- .diagnostic_checks(diagnostics)
  failed_checks <- checks$component[
    !is.na(checks$passed) & !checks$passed
  ]
  full_stationarity <- diagnostics$full_stationarity_assessed %||%
    !is.null(diagnostics$outer_stationarity_passed)
  strict <- finite_solution && isTRUE(converged) &&
    !length(failed_checks) && !identical(full_stationarity, FALSE)
  if (strict) {
    return(list(
      level = "strict-certified",
      reason = "All recorded convergence and KKT gates passed."
    ))
  }

  safe_status <- status %in% c(
    "max_iterations", "inner_call_limit", "line_search_failed"
  )
  residual <- .diagnostic_number(diagnostics$outer_stationarity_residual)
  threshold <- .diagnostic_number(diagnostics$outer_stationarity_threshold)
  factor <- .diagnostic_number(
    diagnostics$control$outer$approximate_stationarity_factor
  )
  if (!is.finite(factor)) factor <- 50
  projection <- .diagnostic_number(
    diagnostics$parameter_projection_residual
  )
  projection_limits <- c(
    threshold,
    .diagnostic_number(diagnostics$control$outer$zero_tolerance)
  )
  projection_limits <- projection_limits[is.finite(projection_limits)]
  projection_limit <- if (length(projection_limits)) {
    max(projection_limits)
  } else {
    NA_real_
  }
  inner_failures <- .diagnostic_number(diagnostics$inner_failures)
  if (!is.finite(inner_failures)) inner_failures <- 0
  no_structural_failure <- !isTRUE(diagnostics$inner_unbounded) &&
    !isTRUE(diagnostics$inner_work_limit_reached) && inner_failures == 0
  approximate <- finite_solution && safe_status &&
    isTRUE(diagnostics$inner_solver_converged) &&
    isTRUE(diagnostics$inner_kkt_passed) &&
    !identical(diagnostics$inner_domain_valid, FALSE) &&
    isTRUE(full_stationarity) && no_structural_failure &&
    is.finite(residual) && is.finite(threshold) && threshold >= 0 &&
    residual <= factor * threshold &&
    is.finite(projection) && is.finite(projection_limit) &&
    projection <= projection_limit &&
    .objective_path_monotone(objective_path)

  if (approximate) {
    stop_reason <- if (identical(status, "line_search_failed")) {
      "a numerically stalled line search"
    } else {
      "a safe work limit"
    }
    return(list(
      level = "balanced-approximate",
      reason = paste0(
        "The fit stopped at ", stop_reason, " with valid inner KKT, ",
        "monotone objective descent, and outer residual within ",
        format(factor), " times its recorded threshold."
      )
    ))
  }
  list(
    level = "failed",
    reason = "The fit did not satisfy either the strict or balanced numerical-quality contract."
  )
}

.diagnostic_guidance <- function(status) {
  switch(
    status,
    converged = "All recorded convergence gates passed.",
    completed = "The computation completed; inspect method-specific diagnostics before interpretation.",
    legacy_parameter_change = paste(
      "The legacy parameter-change rule passed, but full outer stationarity",
      "was not assessed. Use method = 'PG' for a strict certificate."
    ),
    max_iterations = paste(
      "The outer iteration budget was reached. The result is approximate;",
      "use SolverControl('accurate') or increase outer$max_iterations when a stricter solution is required."
    ),
    inner_call_limit = paste(
      "The outer inner-evaluation budget was reached. Increase",
      "outer$max_inner_evaluations only when the extra work is justified."
    ),
    initial_inner_work_limit = paste(
      "The initial SCAD majorization work budget was reached. Increase",
      "inner$scad_majorization_max_total_inner_iterations for a more accurate attempt."
    ),
    line_search_inner_work_limit = paste(
      "SCAD majorization exhausted its work budget during line search. Increase",
      "inner$scad_majorization_max_total_inner_iterations only if additional work is acceptable."
    ),
    initial_inner_unbounded = paste(
      "The initial inner objective has a positive unboundedness certificate.",
      "Review the moments, tuning value, and starting parameter; a larger numerical budget is not a remedy.",
      "When an exact user start is not required, retry with start_strategy = 'auto'."
    ),
    line_search_inner_unbounded = paste(
      "Every admissible line-search candidate encountered a certified unbounded inner objective.",
      "Review the moments and statistical tuning rather than increasing numerical budgets."
    ),
    initial_inner_failure = paste(
      "The initial inner solve failed without an unboundedness certificate.",
      "Inspect inner status and KKT diagnostics, then consider accurate controls or a different starting value."
    ),
    line_search_inner_failure = paste(
      "No line-search candidate produced an acceptable inner solution.",
      "Inspect inner status, KKT residuals, and the starting value."
    ),
    line_search_failed = paste(
      "Valid inner solutions were evaluated but sufficient decrease was not obtained.",
      "A balanced-approximate label indicates a certified numerical stall near the requested",
      "stationarity scale; otherwise inspect outer stationarity and consider more work,",
      "tighter inner controls, or a different starting value."
    ),
    nonfinite_gradient = "The outer gradient became non-finite; inspect the moment function and parameter domain.",
    inner_solver_failure = "The inner solver failed; inspect its terminal status and KKT diagnostics.",
    direction_constraint_violation = paste(
      "The transformation returned by the direction solver did not satisfy",
      "the requested sup-norm constraint. The interval was not reported;",
      "inspect zeta and the ECOS controls."
    ),
    direction_problem_infeasible = paste(
      "The requested direction constraint is infeasible at the supplied zeta.",
      "The interval was not reported. Review the model geometry and choose",
      "the inference tuning deliberately; increasing ECOS iterations is not a remedy."
    ),
    direction_solver_failure = paste(
      "The direction optimization did not return a usable solution for a",
      "reason other than certified primal infeasibility. Inspect",
      "direction_failure_messages and the ECOS controls."
    ),
    too_many_interval_targets = paste(
      "Request a low-dimensional subset of coefficients with fewer targets",
      "than observations."
    ),
    singular_projection = paste(
      "The projected directions are not linearly independent. Review the",
      "estimating equations and choose a smaller subset of identifiable targets."
    ),
    singular_projected_covariance = paste(
      "The projected moment second-moment matrix is singular at the refitted",
      "center. No regularized interval is substituted."
    ),
    singular_projected_information = paste(
      "The target Jacobian does not identify all requested coordinates at",
      "the refitted center. No regularized interval is substituted."
    ),
    not_assessed = "No numerical assessment is available.",
    paste("Terminal status:", status)
  )
}

.diagnostic_checks <- function(diagnostics) {
  rows <- list()
  add <- function(component, passed, residual = NULL, threshold = NULL) {
    rows[[length(rows) + 1L]] <<- data.frame(
      component = component,
      passed = .diagnostic_logical(passed),
      residual = .diagnostic_number(residual),
      threshold = .diagnostic_number(threshold),
      stringsAsFactors = FALSE
    )
  }

  if (!is.null(diagnostics$inner_solver_converged)) {
    add("inner solver", diagnostics$inner_solver_converged)
  }
  if (!is.null(diagnostics$inner_kkt_passed)) {
    add(
      "inner KKT", diagnostics$inner_kkt_passed,
      diagnostics$inner_kkt_residual, diagnostics$inner_kkt_threshold
    )
  }
  if (!is.null(diagnostics$inner_majorization_converged)) {
    add("SCAD majorization", diagnostics$inner_majorization_converged)
  }
  if (!is.null(diagnostics$inner_majorization_monotone)) {
    add("SCAD objective monotonicity", diagnostics$inner_majorization_monotone)
  }
  if (!is.null(diagnostics$outer_stationarity_passed)) {
    add(
      "outer stationarity", diagnostics$outer_stationarity_passed,
      diagnostics$outer_stationarity_residual,
      diagnostics$outer_stationarity_threshold
    )
  }
  if (!is.null(diagnostics$parameter_projection_residual)) {
    projection_threshold <- diagnostics$control$outer$zero_tolerance %||% NULL
    projection_residual <- .diagnostic_number(
      diagnostics$parameter_projection_residual
    )
    projection_passed <- if (is.finite(projection_residual) &&
                               !is.null(projection_threshold)) {
      projection_residual <= projection_threshold
    } else {
      NA
    }
    add(
      "parameter projection", projection_passed,
      projection_residual, projection_threshold
    )
  }
  if (!is.null(diagnostics$direction_constraint_passed)) {
    add(
      "inference direction constraint",
      diagnostics$direction_constraint_passed,
      .diagnostic_max_number(diagnostics$direction_constraint_residual),
      diagnostics$direction_constraint_threshold
    )
  }
  if (!is.null(diagnostics$bias_inner_kkt_passed)) {
    add(
      "over-identification bias KKT",
      diagnostics$bias_inner_kkt_passed,
      diagnostics$bias_inner_kkt_discrepancy,
      diagnostics$bias_inner_kkt_threshold
    )
  }
  if (!is.null(diagnostics$sampler_completed)) {
    add("sampling completed", diagnostics$sampler_completed)
  }
  if (!is.null(diagnostics$final_inner_solver_converged)) {
    add("final multiplier solve", diagnostics$final_inner_solver_converged)
  }
  if (!is.null(diagnostics$final_inner_kkt_passed)) {
    add(
      "final multiplier KKT", diagnostics$final_inner_kkt_passed,
      diagnostics$final_inner_kkt_residual,
      diagnostics$final_inner_kkt_threshold
    )
  }
  if (!is.null(diagnostics$final_target_valid)) {
    add("final sampling target", diagnostics$final_target_valid)
  }
  if (!is.null(diagnostics$inner_failure_fraction_passed)) {
    add(
      "sampling inner failures",
      diagnostics$inner_failure_fraction_passed,
      diagnostics$inner_failure_fraction,
      diagnostics$inner_failure_fraction_threshold
    )
  }
  if (!is.null(diagnostics$sampling_acceptance_passed)) {
    add(
      "MH acceptance rate", diagnostics$sampling_acceptance_passed,
      diagnostics$sampling_acceptance_rate, NULL
    )
  }
  if (!is.null(diagnostics$sampling_weights_passed)) {
    add("MAMIS importance weights", diagnostics$sampling_weights_passed)
  }
  if (!is.null(diagnostics$sampling_ess_passed)) {
    add(
      "MAMIS effective sample size", diagnostics$sampling_ess_passed,
      diagnostics$sampling_ess_fraction,
      diagnostics$sampling_ess_threshold
    )
  }
  if (!is.null(diagnostics$certified)) {
    add("HMAMIS numerical certification", diagnostics$certified)
  }

  if (!length(rows)) {
    return(data.frame(
      component = character(0), passed = logical(0),
      residual = numeric(0), threshold = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  do.call(rbind, rows)
}

.diagnostic_work <- function(diagnostics, extra = numeric(0)) {
  fields <- c(
    inner_calls = "inner calls",
    line_search_evaluations = "line-search evaluations",
    inner_warm_start_uses = "inner warm starts",
    inner_failures = "inner failures",
    inner_unbounded_failures = "certified unbounded inner evaluations",
    inner_work_limit_failures = "inner work-limit failures",
    objective_rejections = "objective rejections",
    line_search_nonfinite_candidates = "non-finite line-search candidates",
    safeguard_refresh_attempts = "safeguard refresh attempts",
    safeguard_refresh_acceptances = "accepted safeguard refreshes",
    safeguard_failure_retries = "safeguard terminal retries",
    safeguard_failure_recoveries = "successful safeguard retries",
    inner_solver_failures = "sampling inner failures",
    domain_rejections = "parameter-domain rejections",
    prior_zero_rejections = "zero-prior MH rejections",
    prior_zero_draws = "zero-prior MAMIS draws",
    invalid_moment_evaluations = "non-finite sampling moments",
    nonfinite_target_evaluations = "non-finite sampling targets",
    retained_draws = "retained MH draws",
    positive_weights = "positive MAMIS weights"
  )
  values <- vapply(names(fields), function(name) {
    .diagnostic_number(diagnostics[[name]])
  }, numeric(1))
  keep <- is.finite(values)
  work <- values[keep]
  names(work) <- unname(fields[keep])
  c(extra, work)
}

.make_diagnostic_summary <- function(type, method, status, converged,
                                     diagnostics, extra_work = numeric(0),
                                     usable = NULL) {
  checks <- .diagnostic_checks(diagnostics)
  failed_checks <- checks$component[!is.na(checks$passed) & !checks$passed]
  full_stationarity <- diagnostics$full_stationarity_assessed %||%
    !is.null(diagnostics$outer_stationarity_passed)
  if (is.null(usable)) {
    usable <- isTRUE(converged) && !length(failed_checks) &&
      !identical(full_stationarity, FALSE)
  }
  quality <- diagnostics$quality %||%
    if (isTRUE(usable)) "strict-certified" else "not-assessed"
  recovery <- list(
    inner_status = diagnostics$inner_status %||% NA_character_,
    inner_core_status = diagnostics$inner_core_status %||% NA_character_,
    inner_route_stage = diagnostics$inner_route_stage %||% NA_character_,
    fallback_used = .diagnostic_logical(diagnostics$inner_fallback_used),
    inner_unbounded = .diagnostic_logical(diagnostics$inner_unbounded),
    inner_work_limit_reached = .diagnostic_logical(
      diagnostics$inner_work_limit_reached
    ),
    inner_call_limit_reached = .diagnostic_logical(
      diagnostics$inner_call_limit_reached
    ),
    line_search_terminal_reason =
      diagnostics$line_search_terminal_reason %||% NA_character_
  )
  structure(
    list(
      type = type,
      method = method,
      status = status,
      converged = converged,
      usable = isTRUE(usable),
      quality = quality,
      strict_certified = identical(quality, "strict-certified"),
      balanced_approximate = identical(quality, "balanced-approximate"),
      sampling_usable = isTRUE(diagnostics$sampling_usable),
      sampling_convergence_assessed = isTRUE(
        diagnostics$sampling_convergence_assessed
      ),
      quality_reason = diagnostics$quality_reason %||% "",
      statistical_scope = diagnostics$statistical_scope %||% "",
      release_calibration = diagnostics$release_calibration %||% "",
      checks = checks,
      failed_checks = failed_checks,
      work = .diagnostic_work(diagnostics, extra_work),
      recovery = recovery,
      guidance = .diagnostic_guidance(status)
    ),
    class = "HDELDiagnosticSummary"
  )
}

#' @rdname result-diagnostics
#' @export
setMethod("diagnose", "ELresult", function(object, ...) {
  result_diagnostics <- object@diagnostics
  if (is.null(result_diagnostics$quality)) {
    objective_path <- if (is(object, "ELresultOPTIM")) {
      object@losses
    } else if (is(object, "ELresultMISSPEC")) {
      object@val_iter
    } else {
      numeric(0)
    }
    quality <- .optimizer_quality(
      method = object@method,
      status = object@status,
      converged = object@converged,
      diagnostics = result_diagnostics,
      parameter = object@theta,
      lambda = object@lambda,
      objective_path = objective_path
    )
    result_diagnostics$quality <- quality$level
    result_diagnostics$quality_reason <- quality$reason
  }
  .make_diagnostic_summary(
    type = "estimation",
    method = object@method,
    status = object@status,
    converged = object@converged,
    diagnostics = result_diagnostics,
    extra_work = c("outer iterations" = object@niter)
  )
})

#' @rdname result-diagnostics
#' @aliases diagnose,ELresultHMAMIS-method
#' @export
setMethod("diagnose", "ELresultHMAMIS", function(object, ...) {
  certified <- isTRUE(object@diagnostics$certified)
  report <- .make_diagnostic_summary(
    type = "sampling", method = "HMAMIS", status = object@status,
    converged = NA, diagnostics = object@diagnostics,
    extra_work = c("batches" = object@niter, "draws" = ncol(object@theta_draws)),
    usable = certified
  )
  report$guidance <- if (certified) {
    "The recorded numerical checks passed."
  } else {
    "Inspect the reported HMAMIS numerical checks and failed points."
  }
  report
})

#' @export
print.HDELDiagnosticSummary <- function(x, ...) {
  cat("HDEL Diagnostic Summary\n",
      "------------------------\n", sep = "")
  cat("type      :", x$type, "\n")
  cat("method    :", x$method, "\n")
  cat("status    :", x$status, "\n")
  cat("converged :", format(x$converged), "\n")
  cat("usable    :", x$usable, "\n")
  cat("quality   :", x$quality, "\n")
  if (nzchar(x$statistical_scope)) {
    cat("scope     :", x$statistical_scope, "\n")
  }
  if (nzchar(x$release_calibration)) {
    cat("calibration:", x$release_calibration, "\n")
  }
  if (nrow(x$checks)) {
    cat("\nChecks:\n")
    print(x$checks, row.names = FALSE)
  }
  if (length(x$work)) {
    cat("\nWork:\n")
    print(data.frame(
      metric = names(x$work), value = unname(x$work),
      row.names = NULL, check.names = FALSE
    ), row.names = FALSE)
  }
  cat("\nGuidance:", x$guidance, "\n")
  invisible(x)
}

.support_tolerance <- function(object, tolerance, component) {
  if (is.null(tolerance)) {
    tolerance <- if (identical(component, "parameter")) {
      object@diagnostics$control$outer$zero_tolerance %||% 1e-6
    } else {
      object@diagnostics$control$inner$lambda_threshold %||% 1e-6
    }
  }
  if (!is.numeric(tolerance) || length(tolerance) != 1L ||
      is.na(tolerance) || !is.finite(tolerance) || tolerance < 0) {
    stop("'tolerance' must be one non-negative finite number.", call. = FALSE)
  }
  tolerance
}

#' Selected parameter and moment indices
#'
#' Extract the one-based support of the fitted parameter or Lagrange multiplier.
#' The default tolerances are taken from the fitted control contract when
#' available. Supplying `tolerance` changes only extraction, not the fitted
#' estimates or their tuning values.
#' For HMAMIS, `selected_parameters()` uses the support selected from the
#' ordinary estimate at the fitted threshold. An explicit `tolerance` is
#' applied to the ordinary estimate for extraction.
#'
#' @param object An `ELresult` object.
#' @param tolerance Optional non-negative support threshold.
#' @return An integer vector of one-based indices. For HMAMIS,
#'   `selected_moments()` returns `NULL` because no single multiplier is fitted.
#' @md
#' @rdname selected-support
#' @export
setMethod("selected_parameters", "ELresult", function(object, tolerance = NULL) {
  tolerance <- .support_tolerance(object, tolerance, "parameter")
  as.integer(which(abs(object@theta) > tolerance))
})

#' @rdname selected-support
#' @aliases selected_parameters,ELresultHMAMIS-method
#' @export
setMethod("selected_parameters", "ELresultHMAMIS", function(object, tolerance = NULL) {
  if (!isTRUE(object@diagnostics$certified)) return(integer(0))
  if (is.null(tolerance)) return(object@support)
  tolerance <- .support_tolerance(object, tolerance, "parameter")
  as.integer(which(abs(object@ordinary_mean) > tolerance))
})

#' @rdname selected-support
#' @export
setMethod("selected_moments", "ELresult", function(object, tolerance = NULL) {
  tolerance <- .support_tolerance(object, tolerance, "moment")
  as.integer(which(abs(object@lambda) > tolerance))
})

#' @rdname selected-support
#' @aliases selected_moments,ELresultHMAMIS-method
#' @export
setMethod("selected_moments", "ELresultHMAMIS", function(object, tolerance = NULL) {
  NULL
})

#' Estimated parameters from an HDEL fit
#' @param object An `ELresult` object.
#' @param ... For sampling results, diagnostic thresholds forwarded to
#'   [sampling_summary()]. Unused for optimization results.
#' @return The fitted parameter vector.
#' @importFrom stats coef
#' @export
setMethod("coef", "ELresult", function(object, ...) object@theta)

#' @rdname coef-ELresult-method
#' @aliases coef,ELresultHMAMIS-method
#' @param type For HMAMIS, the sparse Equation (4) estimate (\code{"eq4"},
#'   the default) or the ordinary weighted mean (\code{"ordinary"}).
#' @export
setMethod("coef", "ELresultHMAMIS", function(object, ..., type = c("eq4", "ordinary")) {
  type <- match.arg(type)
  if (!isTRUE(object@diagnostics$certified)) {
    stop("The HMAMIS fit did not produce certified parameter estimates.",
         call. = FALSE)
  }
  if (identical(type, "ordinary")) object@ordinary_mean else object@theta
})

#' Summarize an HDEL fit
#'
#' Reports parameter estimates and selected supports without inventing standard
#' errors for a high-dimensional penalized empirical-likelihood fit. Numerical
#' interpretation is delegated to the same compact report returned by
#' `diagnose()`.
#' For HMAMIS, the table includes the sparse Equation (4) estimate, the
#' ordinary weighted mean, and the fitted selection indicator.
#' For MH and MAMIS, the default display does not compute Monte Carlo
#' summaries. Use `sampling_summary(fit)` or read `summary(fit)$sampling`
#' to compute them from stored draws. Use `as.list(summary(fit))` for export.
#'
#' @param object An `ELresult` object.
#' @param ... Optional sampling-summary arguments for MH or MAMIS fits.
#'   Unused for other estimation methods.
#' @return An object of class `summary.HDELresult`.
#' @md
#' @export
setMethod("summary", "ELresult", function(object, ...) {
  terms <- names(object@theta)
  if (is.null(terms)) terms <- paste0("theta", seq_along(object@theta))
  parameter_support <- selected_parameters(object)
  sampling_fit <- is(object, "ELresultMH") || is(object, "ELresultMAMIS")
  out <- structure(
    list(
      method = object@method,
      estimates = data.frame(
        term = terms,
        estimate = as.numeric(object@theta),
        selected = seq_along(object@theta) %in% parameter_support,
        stringsAsFactors = FALSE
      ),
      selected_parameters = parameter_support,
      selected_moments = selected_moments(object),
      diagnostics = diagnose(object),
      sampling = NULL
    ),
    class = "summary.HDELresult"
  )
  if (!sampling_fit) return(out)
  if (length(list(...))) {
    out["sampling"] <- list(sampling_summary(object, ...))
    return(out)
  }
  .defer_summary_fields(out, "sampling", object, .single_sampling_fields)
})

#' @rdname summary-ELresult-method
#' @aliases summary,ELresultHMAMIS-method
#' @export
setMethod("summary", "ELresultHMAMIS", function(object, ...) {
  result <- callNextMethod()
  if (length(object@ordinary_mean) == nrow(result$estimates)) {
    result$estimates$ordinary <- as.numeric(object@ordinary_mean)
  }
  result
})

#' @export
print.summary.HDELresult <- function(x, ..., max_coefficients = 10L) {
  if (!is.numeric(max_coefficients) || length(max_coefficients) != 1L ||
      is.na(max_coefficients) || max_coefficients < 1L) {
    stop("'max_coefficients' must be one positive integer.", call. = FALSE)
  }
  cat("High-Dimensional Empirical Likelihood Fit\n",
      "-----------------------------------------\n", sep = "")
  cat("method              :", x$method, "\n")
  cat("status              :", x$diagnostics$status, "\n")
  converged <- x$diagnostics$converged
  if (length(converged) == 1L && !is.na(converged)) {
    cat("converged           :", format(converged), "\n")
  }
  cat("numerical quality   :", x$diagnostics$quality, "\n")
  cat("selected parameters :", length(x$selected_parameters), "\n")
  cat("selected moments    :", if (identical(x$method, "HMAMIS")) {
    "not applicable"
  } else length(x$selected_moments), "\n")
  shown <- utils::head(x$estimates, as.integer(max_coefficients))
  cat("\nParameter estimates", if (nrow(shown) < nrow(x$estimates)) {
    paste0(" (first ", nrow(shown), ")")
  } else "", ":\n", sep = "")
  print(shown, row.names = FALSE)
  if (inherits(x, "HDELDeferredSummary")) {
    cat("\nUse sampling_summary(fit) for Monte Carlo summaries.\n")
  } else if (!is.null(x$sampling)) {
    cat("\nSampling parameter summary (", x$sampling$interval_label,
        "):\n", sep = "")
    print(x$sampling$parameters, row.names = FALSE)
    cat("\nSampling guidance:\n")
    print(x$sampling$guidance, row.names = FALSE)
  }
  if (!isTRUE(x$diagnostics$usable)) {
    cat("\nNumerical note:", x$diagnostics$guidance, "\n")
  }
  invisible(x)
}
