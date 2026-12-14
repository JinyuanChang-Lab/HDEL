.sampling_summary_probabilities <- function(probabilities) {
  if (!is.numeric(probabilities) || length(probabilities) != 2L ||
      anyNA(probabilities) || any(!is.finite(probabilities)) ||
      probabilities[1L] <= 0 || probabilities[2L] >= 1 ||
      probabilities[1L] >= probabilities[2L]) {
    stop(
      "'probabilities' must contain two finite values satisfying 0 < lower < upper < 1.",
      call. = FALSE
    )
  }
  as.numeric(probabilities)
}

.sampling_empirical_quantiles <- function(values, probabilities,
                                          weights = NULL) {
  values <- as.numeric(values)
  if (!length(values) || any(!is.finite(values))) {
    return(rep(NA_real_, length(probabilities)))
  }
  if (is.null(weights)) {
    return(as.numeric(stats::quantile(
      values, probs = probabilities, names = FALSE, type = 7
    )))
  }
  weights <- as.numeric(weights)
  if (length(weights) != length(values) || any(!is.finite(weights)) ||
      any(weights < 0) || !is.finite(sum(weights)) || sum(weights) <= 0) {
    return(rep(NA_real_, length(probabilities)))
  }
  weights <- weights / sum(weights)
  ordering <- order(values)
  values <- values[ordering]
  cumulative <- cumsum(weights[ordering])
  vapply(probabilities, function(probability) {
    values[which(cumulative >= probability)[1L]]
  }, numeric(1))
}

.sampling_guidance_table <- function(report) {
  rows <- list()
  add <- function(level, issue, action) {
    rows[[length(rows) + 1L]] <<- data.frame(
      level = level, issue = issue, action = action,
      stringsAsFactors = FALSE
    )
  }

  if (identical(report$computation_quality, "failed")) {
    action <- if (report$method %in% c("MH", "MAMIS")) {
      paste(
        "Inspect diagnose(), the terminal status, the final multiplier KKT,",
        "the parameter domain, and the moment function before increasing work."
      )
    } else {
      paste(
        "Inspect the collection computation table and each run record; retain",
        "successful fits and resolve recorded errors or failed numerical certificates."
      )
    }
    add("error", "Numerical computation failed", action)
  } else if (identical(report$computation_quality, "warning")) {
    add(
      "warning", "Numerical computation requires inspection",
      paste(
        "Review diagnose() and the method-specific computation thresholds;",
        "increase work only when the recorded failure is a work limit."
      )
    )
  }

  if (identical(report$method, "MH")) {
    if (!isTRUE(report$convergence_assessed)) {
      add(
        "information", "Cross-chain convergence is not assessed",
        "Use mh_chains() with at least two independent seeds and dispersed starts."
      )
    } else if (!isTRUE(report$checks$rhat_passed)) {
      add(
        "warning", "At least one R-hat is above its threshold",
        paste(
          "Run longer independent chains and inspect trace and proposal plots;",
          "do not interpret thinning as a convergence remedy."
        )
      )
    }
    if (!isTRUE(report$checks$absolute_ess_passed)) {
      add(
        "warning", "Absolute MH ESS is below its threshold",
        paste(
          "Increase retained transitions and inspect proposal adaptation and",
          "autocorrelation before relying on simulation summaries."
        )
      )
    }
    if (identical(report$efficiency, "low")) {
      add(
        "information", "MH sampling efficiency is low",
        paste(
          "Inspect proposal_history() and the acceptance rate; adjust the",
          "proposal scale or add iterations if higher precision is required."
        )
      )
    }
  } else if (identical(report$method, "MAMIS")) {
    if (identical(report$monte_carlo_quality, "not-assessed")) {
      add(
        "error", "MAMIS weights are unavailable",
        paste(
          "Inspect the prior support, finite moment evaluations, parameter",
          "bounds, and proposal history before increasing stage sizes."
        )
      )
    } else {
      if (!isTRUE(report$checks$ess_passed)) {
        add(
          "warning", "MAMIS weight ESS is below its threshold",
          paste(
            "Inspect proposal means and covariance conditioning, then consider",
            "more stages or larger batches."
          )
        )
      }
      if (!isTRUE(report$checks$stages_valid)) {
        add(
          "warning", "A MAMIS proposal stage was not updated safely",
          "Inspect proposal_history() for invalid weights or covariance regularization."
        )
      }
    }
  } else if (identical(report$method, "MAMIS-runs")) {
    if (!isTRUE(report$checks$at_least_two_runs)) {
      add(
        "information", "Cross-run stability is not assessed",
        "Obtain at least two numerically eligible runs with independent seeds."
      )
    }
    if (nrow(report$weights) &&
        any(report$weights$monte_carlo_quality != "passed")) {
      add(
        "warning", "At least one run has unstable importance weights",
        paste(
          "Inspect the runwise ESS and maximum weights, then review proposal",
          "history or increase MAMIS stages and batches where justified."
        )
      )
    }
    if (nrow(report$parameters)) {
      add(
        "information", "Cross-run estimate dispersion is descriptive",
        paste(
          "Inspect the reported ranges and standard deviations; HDEL does not",
          "apply a model-specific dispersion threshold."
        )
      )
    }
  }

  if (!length(rows)) {
    add(
      "information", "Configured sampling gates passed",
      paste(
        "No numerical or Monte Carlo action is indicated by the configured",
        "gates; statistical model validity remains a separate assessment."
      )
    )
  }
  do.call(rbind, rows)
}

.new_sampling_summary <- function(method, result_type, probabilities,
                                  parameters, report) {
  structure(list(
    method = method,
    result_type = result_type,
    probabilities = probabilities,
    interval_label = "empirical simulation quantiles (not confidence intervals)",
    parameters = parameters,
    computation_quality = report$computation_quality,
    monte_carlo_quality = report$monte_carlo_quality,
    overall_quality = report$overall_quality,
    ready = report$ready,
    guidance = .sampling_guidance_table(report),
    diagnostics = report
  ), class = "HDELSamplingSummary")
}

# Compute detailed summaries on first access and reuse the result.
.defer_summary_fields <- function(out, fields, object, build) {
  state <- new.env(parent = emptyenv())
  state$fields <- fields
  state$object <- object
  state$build <- build
  attr(out, ".hdel_summary") <- state
  class(out) <- c(class(out), "HDELDeferredSummary")
  out
}

.summary_plain <- function(x) {
  attr(x, ".hdel_summary") <- NULL
  unclass(x)
}

.summary_field <- function(x, i) {
  value <- .subset2(x, i)
  key <- names(x)[i]
  state <- attr(x, ".hdel_summary", exact = TRUE)
  if (!is.null(value) || !key %in% state$fields) return(value)
  if (is.null(state$report)) {
    state$report <- state$build(state$object)
    state$object <- state$build <- NULL
  }
  state$report[[key]]
}

#' @export
`$.HDELDeferredSummary` <- function(x, name) {
  i <- pmatch(name, names(x))
  if (is.na(i)) return(NULL)
  if (!identical(name, names(x)[i]) && isTRUE(getOption("warnPartialMatchDollar"))) {
    warning("Partial match of '", name, "' to '", names(x)[i], "'.", call. = FALSE)
  }
  .summary_field(x, i)
}

#' @export
`[[.HDELDeferredSummary` <- function(x, i, ..., exact = TRUE) {
  if (!missing(i) && length(i) == 1L && !length(list(...))) {
    indices <- stats::setNames(as.list(seq_along(x)), names(x))
    j <- indices[[i, exact = exact]]
    if (is.null(j)) return(NULL)
    return(.summary_field(x, j))
  }
  as.list(x)[[i, ..., exact = exact]]
}

#' @export
`[.HDELDeferredSummary` <- function(x, ...) {
  out <- .summary_plain(x)[...]
  indices <- stats::setNames(seq_along(x), names(x))[...]
  for (i in which(!is.na(indices))) out[i] <- list(.summary_field(x, indices[i]))
  out
}

#' @export
as.list.HDELDeferredSummary <- function(x, ...) x[]

.single_sampling_fields <- function(object) {
  list(sampling = sampling_summary(object))
}

.collection_sampling_fields <- function(object, ...) {
  sampling <- sampling_summary(object, ...)
  report <- sampling$diagnostics
  fields <- c(if (is(object, "ELresultMAMISRuns")) "weights",
              "parameters", "computation_quality", "monte_carlo_quality",
              "overall_quality", "ready")
  c(report[fields], list(sampling = sampling, diagnostics = report))
}

.sampling_collection_summary <- function(object, class, ...) {
  out <- list(status = object@status, records = object@records)
  if (length(list(...))) {
    return(structure(c(out, .collection_sampling_fields(object, ...)), class = class))
  }
  fields <- c(if (is(object, "ELresultMAMISRuns")) "weights",
              "parameters", "computation_quality", "monte_carlo_quality",
              "overall_quality", "ready", "sampling", "diagnostics")
  pending <- stats::setNames(vector("list", length(fields)), fields)
  out <- structure(c(out, pending), class = class)
  .defer_summary_fields(out, fields, object, .collection_sampling_fields)
}

.print_sampling_collection_preview <- function(x, unit) {
  records <- x$records
  cat("status:", x$status, "\n")
  finished <- sum(!is.na(records$status) & records$status != "R_error")
  cat("completed", paste0(unit, "s:"), finished,
      "of", nrow(records), "\n")
  flagged <- which(!records$usable %in% TRUE |
    records$quality %in% c("sampling-warning", "sampling-failed", "not-assessed") |
    nzchar(records$error, keepNA = TRUE))
  if (length(flagged)) {
    cat("Entries with numerical flags:", length(flagged), "\n")
    keys <- intersect(c(unit, "status", "quality", "error"), names(records))
    print(records[utils::head(flagged, 5L), keys, drop = FALSE], row.names = FALSE)
  }
  cat("Use sampling_diagnostics(fit) for detailed checks,\n",
      "or sampling_summary(fit) for Monte Carlo summaries.\n", sep = "")
  invisible(x)
}

.sampling_summary_table <- function(parameter, estimate, dispersion,
                                    quantiles, ess, rhat, replicates, basis) {
  count <- length(parameter)
  data.frame(
    parameter = parameter,
    estimate = as.numeric(estimate),
    dispersion = as.numeric(dispersion),
    quantile_lower = as.numeric(quantiles[, 1L]),
    quantile_upper = as.numeric(quantiles[, 2L]),
    ess = rep_len(as.numeric(ess), count),
    rhat = rep_len(as.numeric(rhat), count),
    replicates = rep_len(as.integer(replicates), count),
    basis = rep_len(as.character(basis), count),
    stringsAsFactors = FALSE
  )
}

#' @rdname sampling_summary
#' @export
setMethod("sampling_summary", "ELresultMH", function(
    object, probabilities = c(0.025, 0.975), ...) {
  probabilities <- .sampling_summary_probabilities(probabilities)
  report <- sampling_diagnostics(object, ...)
  draws <- parameter_draws(object, retained = TRUE)
  labels <- .sampling_parameter_names(object, nrow(draws))
  quantiles <- t(apply(draws, 1L, .sampling_empirical_quantiles,
                       probabilities = probabilities))
  match_index <- match(labels, report$parameters$parameter)
  parameters <- .sampling_summary_table(
    labels, object@theta, report$parameters$sd[match_index], quantiles,
    report$parameters$ess[match_index], report$parameters$rhat[match_index],
    1L, "retained MH draws"
  )
  .new_sampling_summary(
    "MH", "single", probabilities, parameters, report
  )
})

#' @rdname sampling_summary
#' @export
setMethod("sampling_summary", "ELresultMHChains", function(
    object, probabilities = c(0.025, 0.975), ...) {
  probabilities <- .sampling_summary_probabilities(probabilities)
  report <- sampling_diagnostics(object, ...)
  if (!nrow(report$parameters)) {
    parameters <- .sampling_summary_table(
      character(0), numeric(0), numeric(0), matrix(numeric(0), 0L, 2L),
      numeric(0), numeric(0), integer(0), character(0)
    )
  } else {
    fits <- chain_results(object, successful = TRUE)
    fits <- fits[!vapply(fits, function(fit) {
      identical(
        tryCatch(diagnose(fit)$quality,
                 error = function(error) "sampling-failed"),
        "sampling-failed"
      )
    }, logical(1))]
    draws <- lapply(fits, parameter_draws, retained = TRUE)
    pooled <- do.call(cbind, draws)
    quantiles <- t(apply(
      pooled, 1L, .sampling_empirical_quantiles,
      probabilities = probabilities
    ))
    parameters <- .sampling_summary_table(
      report$parameters$parameter, report$parameters$mean,
      report$parameters$sd, quantiles, report$parameters$ess,
      report$parameters$rhat, length(draws), "pooled retained MH draws"
    )
  }
  .new_sampling_summary(
    "MH", "chain collection", probabilities, parameters, report
  )
})

#' @rdname sampling_summary
#' @export
setMethod("sampling_summary", "ELresultMAMIS", function(
    object, probabilities = c(0.025, 0.975), ...) {
  probabilities <- .sampling_summary_probabilities(probabilities)
  report <- sampling_diagnostics(object, ...)
  draws <- parameter_draws(object)
  labels <- .sampling_parameter_names(object, nrow(draws))
  weights <- tryCatch(
    importance_weights(object), error = function(error) numeric(0)
  )
  if (length(weights)) {
    quantiles <- t(apply(
      draws, 1L, .sampling_empirical_quantiles,
      probabilities = probabilities, weights = weights
    ))
    dispersion <- apply(draws, 1L, function(values) {
      center <- sum(weights * values)
      sqrt(sum(weights * (values - center)^2))
    })
    ess <- rep(report$weights$ess, nrow(draws))
  } else {
    quantiles <- matrix(NA_real_, nrow = nrow(draws), ncol = 2L)
    dispersion <- rep(NA_real_, nrow(draws))
    ess <- rep(NA_real_, nrow(draws))
  }
  parameters <- .sampling_summary_table(
    labels, object@theta, dispersion, quantiles, ess,
    rep(NA_real_, nrow(draws)), 1L, "weighted MAMIS draws"
  )
  .new_sampling_summary(
    "MAMIS", "single", probabilities, parameters, report
  )
})

#' @rdname sampling_summary
#' @export
setMethod("sampling_summary", "ELresultMAMISRuns", function(
    object, probabilities = c(0.025, 0.975), ...) {
  probabilities <- .sampling_summary_probabilities(probabilities)
  report <- sampling_diagnostics(object, ...)
  if (!nrow(report$parameters)) {
    parameters <- .sampling_summary_table(
      character(0), numeric(0), numeric(0), matrix(numeric(0), 0L, 2L),
      numeric(0), numeric(0), integer(0), character(0)
    )
  } else {
    quantiles <- t(apply(
      report$estimate_matrix, 1L, .sampling_empirical_quantiles,
      probabilities = probabilities
    ))
    parameters <- .sampling_summary_table(
      report$parameters$parameter, report$parameters$mean,
      report$parameters$sd, quantiles,
      rep(NA_real_, nrow(report$parameters)),
      rep(NA_real_, nrow(report$parameters)),
      report$diagnostic_run_count, "MAMIS run estimates"
    )
  }
  .new_sampling_summary(
    "MAMIS", "run collection", probabilities, parameters, report
  )
})

#' @export
print.HDELSamplingSummary <- function(x, ...) {
  cat("HDEL Sampling Summary\n",
      "----------------------\n", sep = "")
  cat("method             :", x$method, "\n")
  cat("result type        :", x$result_type, "\n")
  cat("computation quality:", x$computation_quality, "\n")
  cat("Monte Carlo quality:", x$monte_carlo_quality, "\n")
  cat("overall quality    :", x$overall_quality, "\n")
  cat("ready              :", x$ready, "\n")
  cat("quantiles          :", format(x$probabilities[1L]), "and",
      format(x$probabilities[2L]), "-", x$interval_label, "\n")
  if (nrow(x$parameters)) {
    cat("\nParameters:\n")
    print(x$parameters, row.names = FALSE)
  }
  cat("\nGuidance:\n")
  print(x$guidance, row.names = FALSE)
  invisible(x)
}
