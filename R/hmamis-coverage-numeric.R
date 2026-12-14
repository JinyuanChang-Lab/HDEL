# Certify both initial and repaired multiplier candidates in native code.

.hmamis_coverage_prior_cache <- function(prior, execution) {
  hmamis_rhs_cache_trial(prior$tau, prior$slab, prior$bound,
                       activation = 4L, build_workers = execution$planned_workers,
                       fast_queries = TRUE, analytic_remainder = TRUE,
                       direct_capacity = 32768L, direct_workers = execution$planned_workers)
}

.hmamis_coverage_parent9 <- function() TRUE

.hmamis_coverage_balance_radius <- function(balance) {
  pmax(balance$value - balance$lower, balance$upper - balance$value) *
    (1 + 2 * .Machine$double.eps)
}

.hmamis_coverage_weights <- function(ctx, proposals, draws, counts, logK, stage,
                                 threshold = numeric(), activity = NULL,
                                 scheme = "soft", J = 0L) {
  if (length(counts) != length(proposals) || sum(counts) != ncol(draws) ||
      length(threshold) > 1L ||
      (length(threshold) && (!is.finite(threshold) || threshold < 0))) {
    stop("Invalid native HMAMIS weighting input.", call. = FALSE)
  }
  tolerance <- 1e-4 / 2^min(stage - 1L, 4L)
  use_parent9 <- identical(scheme, "soft") && .hmamis_coverage_parent9()
  evaluate <- function(parent9) {
    hmamis_balance_trial(ctx$rhs, proposals, draws, as.integer(counts), tolerance,
                         parent9 = parent9)
  }
  weight <- function(balance, rad) {
    if (!length(threshold)) {
      hmamis_learning_weights_trial(
        draws, activity, logK, balance$value, rad, scheme, J, tolerance, details = FALSE
      )
    } else {
      hmamis_reweight_trial(ctx$rhs, draws, logK, balance$value, rad, threshold,
                            weight_tolerance = tolerance, details = FALSE)
    }
  }
  mix <- evaluate(use_parent9)
  rad <- .hmamis_coverage_balance_radius(mix$balance)
  if (use_parent9 && isTRUE(mix$coverage$parent9_points > 0)) {
    retry_reason <- NULL
    if (all(is.finite(rad)) && any(rad > tolerance)) {
      retry_reason <- "Outward-rounded balance radius exceeds the certified density budget"
    } else {
      result <- tryCatch(weight(mix$balance, rad), error = identity)
      if (inherits(result, "error")) {
        retry_reason <- conditionMessage(result)
        if (!grepl(paste0(
          "^Soft activity boundary is uncertified$|^Support threshold is uncertified at coordinate |",
          "^(Learning |Ordinary |Eq[.][(]4[)] ).* exceeds certified budget at index "
        ), retry_reason)) stop(result)
      }
    }
    if (!is.null(retry_reason)) {
      # Wider bounds do not relax activity or support checks.
      first <- mix
      mix <- evaluate(FALSE)
      rad <- .hmamis_coverage_balance_radius(mix$balance)
      result <- weight(mix$balance, rad)
      mix$coverage$requested <- "parent9"
      mix$coverage$weight_retry <- list(
        reason = retry_reason, discarded_parent9_points = first$coverage$parent9_points,
        first_fallback = first$coverage$fallback
      )
      mix$elapsed_seconds <- mix$elapsed_seconds + first$elapsed_seconds
      mix$mixture_seconds <- mix$mixture_seconds + first$mixture_seconds
      mix$build_workers <- max(mix$build_workers %||% 1L, first$build_workers %||% 1L)
      mix$direct_workers <- max(mix$direct_workers %||% 1L, first$direct_workers %||% 1L)
      mix$prefetch_seconds <- (mix$prefetch_seconds %||% 0) + (first$prefetch_seconds %||% 0)
    }
  } else {
    result <- weight(mix$balance, rad)
  }
  # Draws and weights are stored on the result, not in receipts.
  build_used <- max(mix$build_workers %||% 1L, result$build_workers %||% 1L)
  direct_used <- max(mix$direct_workers %||% 1L, result$direct_workers %||% 1L)
  actual <- max(build_used, direct_used)
  available <- ctx$execution$planned_workers %||% 1L
  execution <- c(ctx$execution, list(used_workers = as.integer(actual),
    cache_workers_used = as.integer(build_used), stage_direct_workers_used = as.integer(direct_used),
    actual_reason = if (actual < available) "task_or_native_runtime_limit" else "as_planned"))
  receipt <- list(status = "PASS", N = ncol(draws), counts = as.integer(counts),
                  density_tolerance = tolerance, max_balance_radius = max(rad),
                  log_scale = isTRUE(mix$log_scale),
                  worker_count = as.integer(mix$peak_build_workers),
                  parallel = execution,
                  cache = list(hits = mix$hits, direct = mix$direct,
                               new_cells = mix$cells_built,
                               closed_remainders = mix$closed_remainders,
                               fast_inverse = mix$fast_inverse_queries),
                  prepare_seconds = mix$prepare_seconds,
                  prefetch_seconds = mix$prefetch_seconds,
                  coordinate_seconds = mix$coordinate_seconds,
                  mixture_seconds = mix$mixture_seconds,
                  balance_seconds = mix$elapsed_seconds)
  if (!is.null(mix$coverage)) receipt$coverage <- mix$coverage
  if (!length(threshold)) {
    receipt$finite_score_selection_certified <- TRUE
    return(list(ordinary = result$ordinary, ordinary_weights = result$weights,
                score = result$activity, receipt = receipt))
  }
  receipt$finite_support_certified <- result$support_certified
  receipt$reweight_seconds <- result$total_seconds
  receipt$scope <- "full_prior_relative_proposal_mixture"
  list(ordinary = result$ordinary, sparse = result$eq4,
       support = result$support, ordinary_log_weights = result$logweights,
       reweighted_log_weights = result$eq4_logweights, receipt = receipt)
}
