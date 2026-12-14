.sampling_parameter_names <- function(object, dimension) {
  labels <- rownames(object@theta_draws)
  if (is.null(labels) || length(labels) != dimension || any(!nzchar(labels))) {
    labels <- names(object@theta)
  }
  if (is.null(labels) || length(labels) != dimension || any(!nzchar(labels))) {
    labels <- paste0("theta", seq_len(dimension))
  }
  labels
}

.sampling_computation_table <- function(fits) {
  rows <- lapply(seq_along(fits), function(i) {
    fit <- fits[[i]]
    summary <- tryCatch(diagnose(fit), error = function(error) NULL)
    data.frame(
      result = i,
      status = tryCatch(fit_status(fit), error = function(error) NA_character_),
      quality = if (is.null(summary)) "not-assessed" else summary$quality,
      usable = if (is.null(summary)) FALSE else
        isTRUE(summary$sampling_usable),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.sampling_computation_quality <- function(computation) {
  quality <- computation$quality
  if (any(quality == "sampling-failed")) return("failed")
  if (any(quality == "sampling-warning")) return("warning")
  if (length(quality) && all(quality == "sampling-completed")) return("passed")
  "not-assessed"
}

.sampling_overall_quality <- function(computation_quality,
                                      monte_carlo_quality) {
  if (identical(computation_quality, "failed")) return("failed")
  if (identical(computation_quality, "warning") ||
      identical(monte_carlo_quality, "warning")) return("warning")
  if (identical(computation_quality, "passed") &&
      identical(monte_carlo_quality, "passed")) return("passed")
  "not-assessed"
}

.sampling_overall_reason <- function(overall) {
  switch(
    overall,
    failed = paste(
      "At least one sampling computation failed its numerical contract;",
      "Monte Carlo diagnostics cannot make that result ready for use."
    ),
    warning = paste(
      "The numerical computation or the Monte Carlo diagnostic layer requires",
      "inspection."
    ),
    passed = paste(
      "Both the numerical computation and the configured Monte Carlo gates",
      "passed; this is not a proof of target validity."
    ),
    paste(
      "The numerical computation or Monte Carlo convergence has not been",
      "fully assessed."
    )
  )
}

.sampling_quality_fields <- function(quality, reason, computation) {
  computation_quality <- .sampling_computation_quality(computation)
  overall_quality <- .sampling_overall_quality(computation_quality, quality)
  list(
    quality = quality,
    reason = reason,
    monte_carlo_quality = quality,
    monte_carlo_reason = reason,
    computation_quality = computation_quality,
    computation = computation,
    overall_quality = overall_quality,
    overall_reason = .sampling_overall_reason(overall_quality),
    ready = identical(overall_quality, "passed")
  )
}

.sampling_collection_computation <- function(records, unit) {
  data.frame(
    result = records[[unit]],
    status = records$status,
    quality = records$quality,
    usable = records$usable,
    error = records$error,
    stringsAsFactors = FALSE
  )
}

.validate_sampling_threshold <- function(value, name, lower, upper,
                                         lower_open = FALSE) {
  valid_lower <- if (lower_open) value > lower else value >= lower
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || !valid_lower || value > upper) {
    relation <- if (lower_open) "<" else "<="
    stop("'", name, "' must satisfy ", lower, " ", relation, " ", name,
         " <= ", upper, ".", call. = FALSE)
  }
  as.numeric(value)
}

.resolve_mh_chains <- function(object, chains) {
  additional <- if (is.null(chains)) {
    list()
  } else if (is(chains, "ELresultMH")) {
    list(chains)
  } else if (is.list(chains)) {
    chains
  } else {
    stop("'chains' must be NULL, an ELresultMH object, or a list of them.",
         call. = FALSE)
  }
  fits <- c(list(object), additional)
  if (!all(vapply(fits, is, logical(1), class2 = "ELresultMH"))) {
    stop("Every chain must be an ELresultMH object.", call. = FALSE)
  }
  draws <- lapply(fits, parameter_draws, retained = TRUE)
  dimensions <- vapply(draws, nrow, integer(1))
  if (!length(dimensions) || any(dimensions != dimensions[1L])) {
    stop("Every MH chain must have the same parameter dimension.",
         call. = FALSE)
  }
  if (any(vapply(draws, ncol, integer(1)) < 4L) ||
      any(!vapply(draws, function(x) all(is.finite(x)), logical(1)))) {
    stop("Every retained MH chain must contain at least four finite draws.",
         call. = FALSE)
  }
  draws
}

.mh_ess_one <- function(x, max_lag) {
  n <- length(x)
  variance <- stats::var(x)
  if (!is.finite(variance) || variance <= 0) {
    return(list(ess = if (all(x == x[1L])) n else NA_real_, lag1 = NA_real_))
  }
  ac <- as.numeric(stats::acf(
    x, lag.max = min(max_lag, n - 1L), plot = FALSE, demean = TRUE
  )$acf)
  lag1 <- if (length(ac) >= 2L) ac[2L] else NA_real_
  pair_count <- floor(length(ac) / 2L)
  if (!pair_count) return(list(ess = n, lag1 = lag1))
  pair_sum <- ac[seq.int(1L, 2L * pair_count, by = 2L)] +
    ac[seq.int(2L, 2L * pair_count, by = 2L)]
  first_nonpositive <- which(!is.finite(pair_sum) | pair_sum <= 0)[1L]
  if (!is.na(first_nonpositive)) {
    pair_sum <- pair_sum[seq_len(first_nonpositive - 1L)]
  }
  if (!length(pair_sum)) {
    tau <- 1
  } else {
    pair_sum <- cummin(pair_sum)
    tau <- max(1, -1 + 2 * sum(pair_sum))
  }
  list(ess = min(n, n / tau), lag1 = lag1)
}

.basic_split_rhat <- function(values) {
  n <- nrow(values)
  if (n < 2L || ncol(values) < 2L) return(NA_real_)
  within <- mean(apply(values, 2L, stats::var))
  between <- n * stats::var(colMeans(values))
  if (!is.finite(within) || within < 0 || !is.finite(between)) return(NA_real_)
  if (within == 0) return(if (between == 0) 1 else Inf)
  sqrt(((n - 1) * within / n + between / n) / within)
}

.rank_normalized_split_rhat <- function(chains) {
  n <- min(vapply(chains, length, integer(1)))
  half <- floor(n / 2L)
  if (length(chains) < 2L || half < 2L) return(NA_real_)
  split <- do.call(cbind, lapply(chains, function(x) {
    x <- x[seq_len(n)]
    cbind(x[seq_len(half)], x[seq.int(n - half + 1L, n)])
  }))
  rank_normalize <- function(x) {
    ranks <- rank(x, ties.method = "average")
    stats::qnorm((ranks - 3 / 8) / (length(ranks) + 1 / 4))
  }
  ranked <- matrix(rank_normalize(as.vector(split)), nrow = half)
  folded_values <- abs(split - stats::median(as.vector(split)))
  folded <- matrix(rank_normalize(as.vector(folded_values)), nrow = half)
  max(.basic_split_rhat(ranked), .basic_split_rhat(folded), na.rm = TRUE)
}

.mh_parameter_diagnostic_task <- function(draws, n_by_chain, labels, max_lag) {
  force(draws)
  force(n_by_chain)
  force(labels)
  force(max_lag)
  function(j) {
    per_chain <- lapply(draws, function(x) .mh_ess_one(x[j, ], max_lag))
    pooled <- unlist(lapply(draws, function(x) x[j, ]), use.names = FALSE)
    ess <- min(sum(n_by_chain), sum(vapply(
      per_chain, function(x) x$ess, numeric(1)
    )))
    rhat <- .rank_normalized_split_rhat(lapply(draws, function(x) x[j, ]))
    data.frame(
      parameter = labels[j],
      mean = mean(pooled),
      sd = stats::sd(pooled),
      mcse = stats::sd(pooled) / sqrt(ess),
      relative_mcse = 1 / sqrt(ess),
      ess = ess,
      ess_fraction = ess / sum(n_by_chain),
      lag1_autocorrelation = mean(vapply(
        per_chain, function(x) x$lag1, numeric(1)
      ), na.rm = TRUE),
      rhat = rhat,
      stringsAsFactors = FALSE
    )
  }
}

#' @rdname sampling_diagnostics
#' @param parallel For MH diagnostics, an optional named list with a worker
#'   limit in the same format as \code{\link{SolverControl}}. The default uses
#'   the first available fit's stored settings. For example, set
#'   \code{parallel = list(workers = 1L)} to force serial diagnostics.
#' @details Long-chain MH diagnostics can evaluate independent parameters in
#'   local processes when \pkg{processx} is available. Short workloads stay
#'   serial. ESS, R-hat, and other diagnostic formulas are unchanged. The
#'   \code{parallel} field records the execution used.
#' @export
setMethod(
  "sampling_diagnostics", "ELresultMH",
  function(object, chains = NULL, max_lag = NULL,
           rhat_threshold = 1.05, minimum_ess_fraction = 0.05,
           minimum_ess = 100, ..., parallel = NULL) {
    rhat_threshold <- .validate_sampling_threshold(
      rhat_threshold, "rhat_threshold", 1, Inf
    )
    minimum_ess_fraction <- .validate_sampling_threshold(
      minimum_ess_fraction, "minimum_ess_fraction", 0, 1
    )
    minimum_ess <- .validate_sampling_threshold(
      minimum_ess, "minimum_ess", 1, Inf
    )
    draws <- .resolve_mh_chains(object, chains)
    p <- nrow(draws[[1L]])
    n_by_chain <- vapply(draws, ncol, integer(1))
    if (is.null(max_lag)) {
      max_lag <- max(20L, floor(min(n_by_chain) / 2L))
    }
    if (!is.numeric(max_lag) || length(max_lag) != 1L || is.na(max_lag) ||
        max_lag < 1 || max_lag != as.integer(max_lag)) {
      stop("'max_lag' must be NULL or a positive integer.", call. = FALSE)
    }
    max_lag <- as.integer(max_lag)

    if (is.null(parallel)) parallel <- object@diagnostics$control$parallel %||% list()
    task <- .mh_parameter_diagnostic_task(
      draws, n_by_chain, .sampling_parameter_names(object, p), max_lag
    )
    lag_work <- p * sum(as.double(n_by_chain) * pmin(n_by_chain - 1, max_lag))
    numeric_draws <- all(vapply(draws, function(x)
      is.matrix(x) && is.numeric(x) && !is.object(x), logical(1)))
    jobs <- .hdel_parallel_numeric_map(
      seq_len(p), task, parallel,
      eligible = numeric_draws && lag_work >= 1e8
    )
    metrics <- do.call(rbind, jobs$values)
    rownames(metrics) <- NULL
    rhat_assessed <- length(draws) >= 2L && all(is.finite(metrics$rhat))
    rhat_passed <- rhat_assessed && all(metrics$rhat <= rhat_threshold)
    absolute_ess_passed <- all(is.finite(metrics$ess)) &&
      all(metrics$ess >= minimum_ess)
    efficiency_passed <- all(is.finite(metrics$ess_fraction)) &&
      all(metrics$ess_fraction >= minimum_ess_fraction)
    quality <- if (!rhat_assessed) {
      "not-assessed"
    } else if (rhat_passed && absolute_ess_passed) {
      "passed"
    } else {
      "warning"
    }
    reason <- switch(
      quality,
      `not-assessed` = paste(
        "Only one independent MH chain was supplied; autocorrelation and ESS",
        "are reported, but cross-chain convergence is not assessed."
      ),
      passed = paste(
        "The supplied chains pass the configured R-hat and absolute ESS",
        "reliability gates; this is not a proof of target validity.",
        if (!efficiency_passed) paste(
          "The ESS fraction is low and is reported separately as a",
          "computational-efficiency advisory."
        ) else ""
      ),
      warning = paste(
        "At least one parameter misses the configured R-hat or absolute ESS",
        "reliability gate."
      )
    )
    fits <- c(list(object), if (is.null(chains)) list() else if (
      is(chains, "ELresultMH")
    ) list(chains) else chains)
    computation <- .sampling_computation_table(fits)
    assessment <- .sampling_quality_fields(quality, reason, computation)
    structure(c(list(method = "MH"), assessment, list(
      convergence_assessed = rhat_assessed,
      chain_count = length(draws),
      draws_per_chain = n_by_chain,
      total_draws = sum(n_by_chain),
      max_lag = max_lag,
      efficiency = if (efficiency_passed) "adequate" else "low",
      thresholds = list(
        rhat = rhat_threshold,
        minimum_ess = minimum_ess,
        minimum_ess_fraction = minimum_ess_fraction
      ),
      checks = list(
        rhat_passed = rhat_passed,
        absolute_ess_passed = absolute_ess_passed,
        efficiency_passed = efficiency_passed,
        ess_passed = absolute_ess_passed
      ),
      parameters = metrics,
      parallel = jobs$receipt
    )), class = "HDELSamplingDiagnostics")
  }
)

#' @rdname sampling_diagnostics
#' @export
setMethod(
  "sampling_diagnostics", "ELresultMHChains",
  function(object, chains = NULL, max_lag = NULL,
           rhat_threshold = 1.05, minimum_ess_fraction = 0.05,
           minimum_ess = 100, ..., parallel = NULL) {
    if (!is.null(chains)) {
      stop(
        "An ELresultMHChains object already contains its chains; 'chains' must be NULL.",
        call. = FALSE
      )
    }
    rhat_threshold <- .validate_sampling_threshold(
      rhat_threshold, "rhat_threshold", 1, Inf
    )
    minimum_ess_fraction <- .validate_sampling_threshold(
      minimum_ess_fraction, "minimum_ess_fraction", 0, 1
    )
    minimum_ess <- .validate_sampling_threshold(
      minimum_ess, "minimum_ess", 1, Inf
    )
    if (!is.null(max_lag) &&
        (!is.numeric(max_lag) || length(max_lag) != 1L || is.na(max_lag) ||
         !is.finite(max_lag) || max_lag < 1 ||
         max_lag != as.integer(max_lag))) {
      stop("'max_lag' must be NULL or a positive integer.", call. = FALSE)
    }
    completed_fits <- chain_results(object, successful = TRUE)
    eligible <- !vapply(completed_fits, function(fit) {
      identical(tryCatch(diagnose(fit)$quality,
                         error = function(error) "sampling-failed"),
                "sampling-failed")
    }, logical(1))
    fits <- completed_fits[eligible]
    if (length(fits)) {
      result <- sampling_diagnostics(
        fits[[1L]],
        chains = if (length(fits) > 1L) fits[-1L] else NULL,
        max_lag = max_lag,
        rhat_threshold = rhat_threshold,
        minimum_ess_fraction = minimum_ess_fraction,
        minimum_ess = minimum_ess,
        parallel = parallel
      )
    } else {
      result <- structure(list(
        method = "MH",
        quality = "not-assessed",
        reason = "No MH chain completed, so Monte Carlo quality is not assessed.",
        monte_carlo_quality = "not-assessed",
        monte_carlo_reason =
          "No MH chain completed, so Monte Carlo quality is not assessed.",
        computation_quality = "failed",
        computation = data.frame(),
        overall_quality = "failed",
        overall_reason = paste(
          "Every requested sampling computation failed; Monte Carlo",
          "diagnostics are unavailable."
        ),
        ready = FALSE,
        convergence_assessed = FALSE,
        chain_count = 0L,
        draws_per_chain = integer(0),
        total_draws = 0L,
        max_lag = max_lag,
        efficiency = "not-assessed",
        thresholds = list(
          rhat = rhat_threshold,
          minimum_ess = minimum_ess,
          minimum_ess_fraction = minimum_ess_fraction
        ),
        checks = list(
          rhat_passed = FALSE,
          absolute_ess_passed = FALSE,
          efficiency_passed = FALSE,
          ess_passed = FALSE
        ),
        parameters = data.frame(
          parameter = character(0), mean = numeric(0), sd = numeric(0),
          mcse = numeric(0), relative_mcse = numeric(0), ess = numeric(0),
          ess_fraction = numeric(0), lag1_autocorrelation = numeric(0),
          rhat = numeric(0), stringsAsFactors = FALSE
        )
      ), class = "HDELSamplingDiagnostics")
    }

    computation <- .sampling_collection_computation(object@records, "chain")
    assessment <- .sampling_quality_fields(
      result$monte_carlo_quality, result$monte_carlo_reason, computation
    )
    fields <- c("computation", "computation_quality", "overall_quality",
                "overall_reason", "ready")
    result[fields] <- assessment[fields]
    result$collection_status <- object@status
    result$requested_chain_count <- length(object@chains)
    result$completed_chain_count <- length(completed_fits)
    result$diagnostic_chain_count <- length(fits)
    result$failed_chain_count <- length(object@chains) - length(completed_fits)
    result$excluded_numerical_chain_count <-
      length(completed_fits) - length(fits)
    result$seeds <- object@seeds
    result
  }
)

#' @rdname result-diagnostics
#' @aliases diagnose,ELresultMHChains-method
#' @export
setMethod("diagnose", "ELresultMHChains", function(object, ...) {
  sampling_diagnostics(object, ...)
})

#' Summarize an HDEL MH chain collection
#'
#' @param object An `ELresultMHChains` object.
#' @param ... Diagnostic thresholds forwarded to [sampling_diagnostics()].
#' @return A summary with chain execution records. Without optional arguments,
#'   \code{$sampling}, \code{$parameters}, and \code{$diagnostics} are computed
#'   on first access from the stored chains. Use \code{as.list()} to evaluate
#'   all fields for export.
#' @export
setMethod("summary", "ELresultMHChains", function(object, ...) {
  .sampling_collection_summary(object, "summary.ELresultMHChains", ...)
})

#' @export
print.summary.ELresultMHChains <- function(x, ...) {
  cat("HDEL MH Chain Summary\n",
      "----------------------\n", sep = "")
  if (inherits(x, "HDELDeferredSummary")) {
    return(.print_sampling_collection_preview(x, "chain"))
  }
  cat("status             :", x$status, "\n")
  cat("computation quality:", x$computation_quality, "\n")
  cat("Monte Carlo quality:", x$monte_carlo_quality, "\n")
  cat("overall quality    :", x$overall_quality, "\n")
  cat("ready              :", x$ready, "\n")
  print(x$records, row.names = FALSE)
  if (nrow(x$parameters)) print(x$parameters, row.names = FALSE)
  cat("\nGuidance:\n")
  print(x$sampling$guidance, row.names = FALSE)
  invisible(x)
}

.mamis_stage_table <- function(object) {
  d <- object@diagnostics
  draws <- as.integer(d$stage_draws %||% integer(0))
  k <- length(draws)
  if (!k) return(data.frame())
  recycle <- function(value, default = NA_real_) {
    if (is.null(value) || length(value) != k) rep(default, k) else value
  }
  ess <- as.numeric(recycle(d$stage_weight_ess))
  data.frame(
    stage = seq_len(k),
    draws = draws,
    ess = ess,
    ess_fraction = ess / draws,
    maximum_normalized_weight = as.numeric(
      recycle(d$stage_maximum_normalized_weight)
    ),
    weight_entropy = as.numeric(recycle(d$stage_weight_entropy)),
    entropy_ess = as.numeric(recycle(d$stage_entropy_ess)),
    entropy_ess_fraction = as.numeric(recycle(d$stage_entropy_ess)) / draws,
    positive_weight_fraction = as.numeric(
      recycle(d$stage_positive_weights)
    ) / draws,
    inner_failure_fraction = as.numeric(
      recycle(d$stage_inner_failures, 0)
    ) / draws,
    domain_rejection_fraction = as.numeric(
      recycle(d$stage_domain_rejections, 0)
    ) / draws,
    weights_valid = as.logical(recycle(d$stage_weights_valid, NA)),
    weight_degenerate = as.logical(
      recycle(d$stage_weight_degenerate, NA)
    ),
    consecutive_degenerate_stages = as.integer(
      recycle(d$stage_consecutive_degenerate, 0)
    ),
    proposal_updated = as.logical(recycle(d$stage_update_applied, NA)),
    covariance_min_eigenvalue = as.numeric(
      recycle(d$stage_covariance_min_eigenvalue)
    ),
    covariance_condition = as.numeric(
      recycle(d$stage_covariance_condition)
    ),
    covariance_update_valid = as.logical(
      recycle(d$stage_covariance_update_valid, NA)
    ),
    covariance_recovery = as.character(
      recycle(d$stage_covariance_recovery, "not_recorded")
    ),
    covariance_eigenvalue_repaired = as.logical(
      recycle(d$stage_covariance_eigenvalue_repaired, NA)
    ),
    covariance_additional_ridge = as.logical(
      recycle(d$stage_covariance_additional_ridge, NA)
    ),
    covariance_fallback_previous = as.logical(
      recycle(d$stage_covariance_fallback_previous, NA)
    ),
    covariance_ridge_added = as.numeric(
      recycle(d$stage_covariance_ridge_added, 0)
    ),
    seconds = as.numeric(recycle(d$stage_seconds)),
    stringsAsFactors = FALSE
  )
}

.mamis_proposal_history <- function(object, stages) {
  d <- object@diagnostics
  means <- d$proposal_means %||% matrix(numeric(0), 0, 0)
  covariance <- d$proposal_covariances %||% array(numeric(0), c(0, 0, 0))
  list(
    means = means,
    covariances = covariance,
    stages = stages,
    initial_covariance_scale =
      d$initial_covariance_scale %||% NA_real_,
    degrees_of_freedom = d$degrees_of_freedom %||% NA_real_,
    covariance_to_scale_factor =
      d$proposal_covariance_to_scale_factor %||% NA_real_,
    covariance_definition =
      d$proposal_covariance_definition %||% NA_character_,
    covariance_regularization =
      d$covariance_regularization %||% NA_real_,
    covariance_condition_limit =
      d$covariance_condition_limit %||% NA_real_,
    persistent_weight_degeneracy =
      isTRUE(d$persistent_weight_degeneracy),
    degeneracy_trigger_stage =
      d$degeneracy_trigger_stage %||% NA_integer_,
    degeneracy_patience =
      d$mamis_degeneracy_patience %||% NA_integer_,
    degeneracy_action =
      d$mamis_degeneracy_action %||% NA_character_
  )
}

#' @rdname proposal_history
#' @export
setMethod("proposal_history", "ELresultMAMIS", function(object, ...) {
  .mamis_proposal_history(object, .mamis_stage_table(object))
})

#' @rdname sampling_diagnostics
#' @export
setMethod(
  "sampling_diagnostics", "ELresultMAMIS",
  function(object, chains = NULL, max_lag = NULL,
           rhat_threshold = 1.05, minimum_ess_fraction = 0.05,
           minimum_ess = 100, ...) {
    if (!is.null(chains)) {
      stop("'chains' is used only for MH results.", call. = FALSE)
    }
    minimum_ess_fraction <- .validate_sampling_threshold(
      minimum_ess_fraction, "minimum_ess_fraction", 0, 1
    )
    raw_weights <- as.numeric(object@weights)
    raw_total <- sum(raw_weights)
    weights_valid <- length(raw_weights) > 0L &&
      all(is.finite(raw_weights)) && all(raw_weights >= 0) &&
      is.finite(raw_total) && raw_total > 0
    if (!weights_valid) {
      computation <- .sampling_computation_table(list(object))
      reason <- paste(
        "The final MAMIS weights cannot be normalized, so weight stability",
        "and effective sample size are not assessed."
      )
      assessment <- .sampling_quality_fields("not-assessed", reason, computation)
      stages <- .mamis_stage_table(object)
      return(structure(c(list(method = "MAMIS"), assessment, list(
        convergence_assessed = NA,
        thresholds = list(minimum_ess_fraction = minimum_ess_fraction),
        checks = list(ess_passed = FALSE, stages_valid = FALSE),
        weights = data.frame(
          draws = length(raw_weights),
          positive_weights = sum(is.finite(raw_weights) & raw_weights > 0),
          ess = NA_real_, ess_fraction = NA_real_, entropy_ess = NA_real_,
          entropy_ess_fraction = NA_real_,
          coefficient_of_variation = NA_real_,
          maximum_normalized_weight = NA_real_,
          top_1_percent_share = NA_real_, top_10_percent_share = NA_real_,
          stringsAsFactors = FALSE
        ),
        stages = stages,
        proposal = .mamis_proposal_history(object, stages)
      )), class = "HDELSamplingDiagnostics"))
    }
    weights <- raw_weights / raw_total
    n <- length(weights)
    positive <- weights > 0
    entropy <- -sum(weights[positive] * log(weights[positive]))
    entropy_ess <- exp(entropy)
    sorted_weights <- sort(weights, decreasing = TRUE)
    top_share <- function(fraction) {
      count <- max(1L, ceiling(n * fraction))
      sum(sorted_weights[seq_len(count)])
    }
    ess <- effective_sample_size(object)
    weight_summary <- data.frame(
      draws = n,
      positive_weights = sum(positive),
      ess = ess,
      ess_fraction = ess / n,
      entropy_ess = entropy_ess,
      entropy_ess_fraction = entropy_ess / n,
      coefficient_of_variation = stats::sd(weights) / mean(weights),
      maximum_normalized_weight = max(weights),
      top_1_percent_share = top_share(0.01),
      top_10_percent_share = top_share(0.10),
      stringsAsFactors = FALSE
    )
    ess_passed <- is.finite(weight_summary$ess_fraction) &&
      weight_summary$ess_fraction >= minimum_ess_fraction
    stages <- .mamis_stage_table(object)
    covariance_updates_valid <-
      is.null(object@diagnostics$stage_covariance_update_valid) ||
      all(stages$covariance_update_valid %in% TRUE)
    stages_valid <- !nrow(stages) ||
      (all(stages$weights_valid %in% TRUE) &&
       all(stages$proposal_updated %in% TRUE) &&
       covariance_updates_valid)
    persistent_degeneracy <-
      isTRUE(object@diagnostics$persistent_weight_degeneracy)
    quality <- if (ess_passed && stages_valid && !persistent_degeneracy) {
      "passed"
    } else {
      "warning"
    }
    reason <- if (identical(quality, "passed")) {
      paste(
        "The final weights and every recorded proposal update pass the",
        "configured broad diagnostic gates; this is not a proof of target validity."
      )
    } else {
      paste(
        "The final ESS gate, persistent-degeneracy check, or at least one",
        "recorded proposal update requires inspection."
      )
    }
    computation <- .sampling_computation_table(list(object))
    assessment <- .sampling_quality_fields(quality, reason, computation)
    structure(c(list(method = "MAMIS"), assessment, list(
      convergence_assessed = NA,
      thresholds = list(minimum_ess_fraction = minimum_ess_fraction),
      checks = list(
        ess_passed = ess_passed,
        stages_valid = stages_valid,
        persistent_degeneracy_absent = !persistent_degeneracy
      ),
      weights = weight_summary,
      stages = stages,
      proposal = .mamis_proposal_history(object, stages)
    )), class = "HDELSamplingDiagnostics")
  }
)

#' @rdname sampling_diagnostics
#' @export
setMethod(
  "sampling_diagnostics", "ELresultMAMISRuns",
  function(object, chains = NULL, max_lag = NULL,
           rhat_threshold = 1.05, minimum_ess_fraction = 0.05,
           minimum_ess = 100, ...) {
    if (!is.null(chains)) {
      stop("'chains' is used only for MH results.", call. = FALSE)
    }
    minimum_ess_fraction <- .validate_sampling_threshold(
      minimum_ess_fraction, "minimum_ess_fraction", 0, 1
    )
    completed_index <- which(!vapply(object@runs, is.null, logical(1)))
    numerical_quality <- vapply(completed_index, function(index) {
      tryCatch(
        diagnose(object@runs[[index]])$quality,
        error = function(error) "not-assessed"
      )
    }, character(1))
    candidate_index <- completed_index[numerical_quality != "sampling-failed"]

    run_reports <- lapply(candidate_index, function(index) {
      tryCatch(
        sampling_diagnostics(
          object@runs[[index]],
          minimum_ess_fraction = minimum_ess_fraction
        ),
        error = function(error) NULL
      )
    })
    valid_report <- !vapply(run_reports, is.null, logical(1))
    diagnostic_index <- candidate_index[valid_report]
    run_reports <- run_reports[valid_report]

    weights <- if (length(run_reports)) {
      do.call(rbind, lapply(seq_along(run_reports), function(position) {
        report <- run_reports[[position]]
        data.frame(
          run = diagnostic_index[position],
          seed = object@seeds[diagnostic_index[position]],
          report$weights,
          monte_carlo_quality = report$monte_carlo_quality,
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
      }))
    } else {
      data.frame(
        run = integer(0), seed = integer(0), draws = integer(0),
        positive_weights = integer(0), ess = numeric(0),
        ess_fraction = numeric(0), entropy_ess = numeric(0),
        entropy_ess_fraction = numeric(0),
        coefficient_of_variation = numeric(0),
        maximum_normalized_weight = numeric(0),
        top_1_percent_share = numeric(0), top_10_percent_share = numeric(0),
        monte_carlo_quality = character(0), stringsAsFactors = FALSE
      )
    }
    rownames(weights) <- NULL

    estimates <- if (length(diagnostic_index)) {
      do.call(cbind, lapply(
        object@runs[diagnostic_index], function(fit) as.numeric(fit@theta)
      ))
    } else {
      matrix(numeric(0), nrow = nrow(object@initial_values), ncol = 0L)
    }
    labels <- rownames(object@initial_values)
    if (is.null(labels) || length(labels) != nrow(estimates) ||
        any(!nzchar(labels))) {
      labels <- paste0("theta", seq_len(nrow(estimates)))
    }
    parameters <- if (ncol(estimates)) {
      standard_deviation <- if (ncol(estimates) >= 2L) {
        apply(estimates, 1L, stats::sd)
      } else {
        rep(NA_real_, nrow(estimates))
      }
      data.frame(
        parameter = labels,
        mean = rowMeans(estimates),
        sd = standard_deviation,
        mcse_of_run_mean = standard_deviation / sqrt(ncol(estimates)),
        minimum = apply(estimates, 1L, min),
        maximum = apply(estimates, 1L, max),
        range = apply(estimates, 1L, function(value) diff(range(value))),
        run_count = rep(ncol(estimates), nrow(estimates)),
        stringsAsFactors = FALSE
      )
    } else {
      data.frame(
        parameter = character(0), mean = numeric(0), sd = numeric(0),
        mcse_of_run_mean = numeric(0), minimum = numeric(0),
        maximum = numeric(0), range = numeric(0), run_count = integer(0),
        stringsAsFactors = FALSE
      )
    }

    quality <- if (length(run_reports) < 2L) {
      "not-assessed"
    } else if (all(vapply(
      run_reports,
      function(report) identical(report$monte_carlo_quality, "passed"),
      logical(1)
    ))) {
      "passed"
    } else {
      "warning"
    }
    reason <- switch(
      quality,
      `not-assessed` = paste(
        "Fewer than two numerically eligible MAMIS runs were available;",
        "cross-run stability is not assessed."
      ),
      passed = paste(
        "At least two independent runs pass the configured importance-weight",
        "gate. Cross-run estimate dispersion is reported descriptively and",
        "does not use a model-specific pass threshold."
      ),
      warning = paste(
        "At least one numerically eligible run misses the configured",
        "importance-weight gate; cross-run estimate dispersion is also",
        "reported for inspection."
      )
    )
    computation <- .sampling_collection_computation(object@records, "run")
    assessment <- .sampling_quality_fields(quality, reason, computation)
    structure(c(list(method = "MAMIS-runs"), assessment, list(
      convergence_assessed = length(run_reports) >= 2L,
      thresholds = list(minimum_ess_fraction = minimum_ess_fraction),
      checks = list(
        at_least_two_runs = length(run_reports) >= 2L,
        all_weight_diagnostics_passed = identical(quality, "passed")
      ),
      weights = weights,
      parameters = parameters,
      estimate_matrix = estimates,
      collection_status = object@status,
      requested_run_count = length(object@runs),
      completed_run_count = length(completed_index),
      diagnostic_run_count = length(diagnostic_index),
      failed_run_count = length(object@runs) - length(completed_index),
      excluded_numerical_run_count =
        length(completed_index) - length(diagnostic_index),
      seeds = object@seeds,
      run_diagnostics = run_reports,
      dispersion_role = "descriptive"
    )), class = "HDELSamplingDiagnostics")
  }
)

#' @rdname result-diagnostics
#' @aliases diagnose,ELresultMAMISRuns-method
#' @export
setMethod("diagnose", "ELresultMAMISRuns", function(object, ...) {
  sampling_diagnostics(object, ...)
})

#' Summarize repeated HDEL MAMIS computations
#'
#' @param object An `ELresultMAMISRuns` object.
#' @param ... Diagnostic thresholds forwarded to [sampling_diagnostics()].
#' @return A summary with run execution records. Without optional arguments,
#'   \code{$sampling}, \code{$weights}, and \code{$diagnostics} are computed
#'   on first access from the stored runs. Use \code{as.list()} to evaluate
#'   all fields for export.
#' @export
setMethod("summary", "ELresultMAMISRuns", function(object, ...) {
  .sampling_collection_summary(object, "summary.ELresultMAMISRuns", ...)
})

#' @export
print.summary.ELresultMAMISRuns <- function(x, ...) {
  cat("HDEL MAMIS Run Summary\n",
      "-----------------------\n", sep = "")
  if (inherits(x, "HDELDeferredSummary")) {
    return(.print_sampling_collection_preview(x, "run"))
  }
  cat("status             :", x$status, "\n")
  cat("computation quality:", x$computation_quality, "\n")
  cat("Monte Carlo quality:", x$monte_carlo_quality, "\n")
  cat("overall quality    :", x$overall_quality, "\n")
  cat("ready              :", x$ready, "\n")
  print(x$records, row.names = FALSE)
  if (nrow(x$weights)) print(x$weights, row.names = FALSE)
  if (nrow(x$parameters)) print(x$parameters, row.names = FALSE)
  cat("\nGuidance:\n")
  print(x$sampling$guidance, row.names = FALSE)
  invisible(x)
}

#' @export
print.HDELSamplingDiagnostics <- function(x, ...) {
  cat("HDEL sampling diagnostics\n",
      "---------------------------\n", sep = "")
  cat("method             :", x$method, "\n")
  cat("computation quality:", x$computation_quality, "\n")
  cat("Monte Carlo quality:", x$monte_carlo_quality, "\n")
  cat("overall quality    :", x$overall_quality, "\n")
  cat("ready              :", x$ready, "\n")
  if (identical(x$method, "MH")) {
    cat("chains  :", x$chain_count, "\n")
    cat("efficiency:", x$efficiency, "\n")
    print(x$parameters, row.names = FALSE)
  } else if (identical(x$method, "MAMIS-runs")) {
    cat("runs               :", x$diagnostic_run_count, "of",
        x$requested_run_count, "diagnostically eligible\n")
    if (nrow(x$weights)) print(x$weights, row.names = FALSE)
    if (nrow(x$parameters)) print(x$parameters, row.names = FALSE)
  } else {
    print(x$weights, row.names = FALSE)
    if (nrow(x$stages)) print(x$stages, row.names = FALSE)
  }
  cat("Monte Carlo note   :", x$monte_carlo_reason, "\n")
  cat("overall note       :", x$overall_reason, "\n")
  invisible(x)
}
