# HMAMIS consumes moment values, not model metadata.
.hmamis_moments <- function(moment_fun, theta, expected = NULL) {
  value <- moment_fun(theta)
  if (!is.matrix(value) || !is.numeric(value) || is.complex(value) ||
      nrow(value) < 2L || ncol(value) < 1L || any(!is.finite(value)) ||
      (!is.null(expected) && !identical(dim(value), expected))) {
    stop("HMAMIS requires a finite real numeric moment matrix with fixed dimensions.",
         call. = FALSE)
  }
  value
}

.hmamis_moment_input <- function(moment_fun, theta0) {
  anchor <- .hmamis_moments(moment_fun, theta0)
  shape <- dim(anchor)
  list(anchor = anchor, parameter_dimension = length(theta0),
       evaluate = function(theta) .hmamis_moments(moment_fun, theta, shape),
       instrumented = isdebugged(moment_fun) || inherits(moment_fun, "functionWithTrace"))
}

.hmamis_profile_limit <- function(stage) {
  stage <- .validate_count(stage, "stage")
  0.01 / 2^min(stage - 1L, 4L)
}

# Preserve callback order and draws with either evaluator.
.hmamis_profile_batch <- function(input, draws, tuning, stage, options, details = FALSE,
                                  certify = hmamis_profile_cpp, buffered = NULL) {
  limit <- .hmamis_profile_limit(stage)
  if (!is.matrix(draws) || !is.numeric(draws) || is.complex(draws) ||
      nrow(draws) != input$parameter_dimension || !ncol(draws) ||
      any(!is.finite(draws))) {
    stop("Invalid parameter draws for the HMAMIS profile.", call. = FALSE)
  }
  n <- ncol(draws)
  logK <- numeric(n)
  max_gap <- 0
  plateau_count <- 0L
  if (details) {
    lower <- upper <- gap <- numeric(n)
    plateau <- logical(n)
    status <- character(n)
    repaired <- 0L
  }
  next_proof <- if (is.null(buffered)) function(i) {
    certify(input$evaluate(draws[, i]), tuning, limit, options)
  } else buffered(input, draws, tuning, limit, options, certify)
  for (i in seq_len(n)) {
    proof <- next_proof(i)
    if (!isTRUE(proof$certified) || !is.finite(proof$log_kernel) ||
        !is.finite(proof$gap) || proof$gap < 0 || proof$gap > limit) {
      stop(sprintf("HMAMIS profile check failed at batch %d, draw %d (%s).",
                   stage, i, proof$status), call. = FALSE)
    }
    logK[i] <- proof$log_kernel
    max_gap <- max(max_gap, proof$gap)
    plateau_count <- plateau_count + isTRUE(proof$plateau)
    if (details) {
      lower[i] <- proof$lower
      upper[i] <- proof$upper
      gap[i] <- proof$gap
      plateau[i] <- isTRUE(proof$plateau)
      status[i] <- proof$status
      repaired <- repaired + isTRUE(proof$repaired)
    }
  }
  out <- list(logK = logK, max_gap = max_gap, plateau_count = plateau_count,
              certificate_scope = proof$certificate_scope)
  if (details) {
    out <- c(out, list(lower = lower, upper = upper, gap = gap,
                       certified = rep(TRUE, n), plateau = plateau, status = status,
                       limit = limit, fallback_count = repaired))
  }
  out
}

# Pass the supplied moment matrix with an exact unit residual.
.hmamis_interval_calculator <- function(n, repair_only = FALSE) {
  U <- matrix(0, n, 1L)
  unit_residual <- rep(1, n)
  x <- matrix(0, 1L, 1L)
  function(G, tuning, limit, options) {
    check <- function(lambda) hmamis_coverage_profile_proof_cpp(
      U, G, unit_residual, x, lambda, tuning, FALSE, limit, 1L)
    repaired <- repair_only
    if (!repaired) {
      candidate <- hmamis_coverage_candidates_cpp(U, G, unit_residual, x,
        tuning, FALSE, limit, 1L)$lambda
      proof <- check(candidate)
      repaired <- !isTRUE(proof$certified)
    }
    if (repaired) {
      lambda <- hmamis_profile_cpp(G, tuning, limit / 16, options)$lambda
      proof <- check(matrix(lambda, ncol = 1L))
    }
    list(certified = proof$certified, log_kernel = proof$logK, gap = proof$gap,
         lower = proof$lower, upper = proof$upper, status = proof$status,
         plateau = identical(proof$plateau, "inside"), repaired = repaired,
         certificate_scope = "supplied_moment_native_outward_interval")
  }
}

.hmamis_profile_parallel_plan <- function(input, counts, setting) {
  shape <- dim(input$anchor)
  bytes <- 8 * prod(as.double(shape))
  # Bound native workspace use; do not retain rejected multipliers.
  block <- as.integer(min(16, floor(96 * 1024^2 / bytes)))
  plan <- .hdel_density_parallel_plan(setting, min(max(counts), block),
    prod(as.double(shape)) < 2^15, "small_profile_workload")
  if (plan$planned_workers > 1L) {
    reason <- if (isTRUE(input$instrumented) || !identical(as.integer(getOption("warn", 0L)), 0L)) {
      "caller_execution_required"
    } else if (!.mamis_reference_blas()) "blas_thread_safety_unverified" else NULL
    if (!is.null(reason)) {
      plan$planned_workers <- 1L
      plan$reason <- reason
    }
  }
  plan$block_size <- max(1L, block)
  plan
}

.hmamis_buffered_proofs <- function(plan, fit_state, repair,
                                    native = hmamis_profile_block_cpp) {
  telemetry <- new.env(parent = emptyenv())
  telemetry$used <- telemetry$candidate_used <- telemetry$proof_used <- 1L
  telemetry$candidate_s <- telemetry$proof_s <- 0
  factory <- function(input, draws, tuning, limit, options, scalar) {
    first <- 0L; last <- 0L
    matrices <- list(); result <- NULL; callback_error <- NULL
    checked_value <- function(item) {
      list(certified = result$certified[[item]], log_kernel = result$logK[[item]],
           gap = result$gap[[item]], lower = result$lower[[item]], upper = result$upper[[item]],
           status = result$status[[item]], plateau = result$plateau[[item]],
           repaired = FALSE, certificate_scope = "supplied_moment_native_outward_interval")
    }
    function(i) {
      if (i > last) {
        if (!is.null(callback_error)) stop(callback_error)
        first <<- i
        end <- min(ncol(draws), i + if (isTRUE(fit_state$disabled)) 0L else plan$block_size - 1L)
        current <- vector("list", end - i + 1L)
        nvalid <- 0L
        for (j in seq.int(i, end)) {
          g <- tryCatch(input$evaluate(draws[, j]), error = identity)
          if (inherits(g, "error")) {
            callback_error <<- g
            break
          }
          if (!is.double(g)) storage.mode(g) <- "double"
          nvalid <- nvalid + 1L
          current[[nvalid]] <- g
        }
        if (nvalid == 0L) stop(callback_error)
        last <<- i + nvalid - 1L
        matrices <<- current[seq_len(nvalid)]
        result <<- if (nvalid > 1L && !isTRUE(fit_state$disabled)) {
          native(matrices, tuning, limit, plan$planned_workers)
        } else NULL
        if (!is.null(result) && !isTRUE(result$enabled)) {
          fit_state$disabled <- TRUE
          fit_state$reason <- "native_profile_unavailable"
        }
        if (isTRUE(result$enabled)) {
          telemetry$candidate_used <- max(telemetry$candidate_used, result$candidate_workers)
          telemetry$proof_used <- max(telemetry$proof_used, result$proof_workers)
          telemetry$used <- max(telemetry$candidate_used, telemetry$proof_used)
          telemetry$candidate_s <- telemetry$candidate_s + result$candidate_seconds
          telemetry$proof_s <- telemetry$proof_s + result$proof_seconds
          # Check a nonzero profile serially before accepting threaded results.
          probe <- which(result$attempted & result$certified & !result$plateau)
          if (length(probe) && !isTRUE(fit_state$verified)) {
            k <- probe[[1L]]
            reference <- scalar(matrices[[k]], tuning, limit, options)
            if (!identical(checked_value(k), reference, num.eq = FALSE)) {
              fit_state$disabled <- TRUE
              fit_state$reason <- "profile_preflight_difference"
              result <<- NULL
            } else fit_state$verified <- TRUE
          }
        }
      }
      item <- i - first + 1L
      g <- matrices[[item]]
      if (!isTRUE(result$enabled) || !result$attempted[[item]]) {
        return(scalar(g, tuning, limit, options))
      }
      if (!result$certified[[item]]) return(repair(g, tuning, limit, options))
      checked_value(item)
    }
  }
  list(factory = factory, telemetry = telemetry)
}
