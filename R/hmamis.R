.hmamis_pilot <- function(input, theta, bound, relative_step) {
  p <- length(theta)
  base <- colMeans(input$anchor)
  jacobian <- vapply(seq_len(p), function(j) {
    step <- min(relative_step * (1 + abs(theta[j])),
                0.5 * (bound - abs(theta[j])))
    shifted <- theta
    shifted[j] <- theta[j] + step
    if (shifted[j] == theta[j]) return(numeric(length(base)))
    value <- input$evaluate(shifted)
    (colMeans(value) - base) / (shifted[j] - theta[j])
  }, numeric(length(base)))
  dim(jacobian) <- c(length(base), p)
  if (any(!is.finite(jacobian))) {
    stop("HMAMIS could not compute finite moment derivatives at theta0.",
         call. = FALSE)
  }
  norm <- sqrt(colSums(jacobian^2))
  valid <- is.finite(norm) & norm > 0
  score <- numeric(p)
  scaled <- sweep(jacobian[, valid, drop = FALSE], 2L, norm[valid], "/")
  if (any(valid)) score[valid] <- abs(drop(crossprod(scaled, base)))
  rank <- order(-score, seq_len(p))
  active <- utils::head(rank[valid[rank]], min(20L, p))
  anchor <- theta
  if (length(active)) {
    derivative <- sweep(jacobian[, active, drop = FALSE], 2L, norm[active], "/")
    normal <- crossprod(derivative) + diag(1e-4, length(active))
    change <- -drop(solve(normal, crossprod(derivative, base))) / norm[active]
    for (step in c(1, 0.5, 0.25)) {
      candidate <- theta
      candidate[active] <- pmax(-0.875 * bound, pmin(0.875 * bound,
                                                   theta[active] + step * change))
      candidate_moments <- input$evaluate(candidate)
      if (sum(colMeans(candidate_moments)^2) < sum(base^2)) {
        anchor <- candidate
        break
      }
    }
  }
  list(center = as.numeric(theta), score = numeric(p), pilot_rank = rank,
       pilot_center = as.numeric(anchor))
}

.hmamis_log_sum_exp <- function(x) {
  hi <- max(x)
  if (!is.finite(hi)) return(hi)
  hi + log(sum(exp(x - hi)))
}

.hmamis_normalize <- function(log_weight) {
  normalizer <- .hmamis_log_sum_exp(log_weight)
  if (!is.finite(normalizer) || anyNA(log_weight) || any(log_weight == Inf)) {
    stop("HMAMIS importance weights could not be normalized.", call. = FALSE)
  }
  log_weight - normalizer
}

.hmamis_row_weighted_mean <- function(draws, log_weights) {
  drop(draws %*% exp(log_weights))
}

# Draw, certify, then learn; skip learning after the final batch.
.hmamis_run_batches <- function(theta0, prior, tuning, sampling, initial,
                                draw, evaluate, learn, finish, verbose) {
  counts <- sampling$batch_sizes
  n_stage <- length(counts)
  state <- initial
  history <- vector("list", n_stage)
  started <- proc.time()[["elapsed"]]
  for (stage in seq_len(n_stage)) {
    count <- counts[stage]
    batch <- draw(state, stage, count)
    x <- batch$draws
    if (!isTRUE(batch$valid) || !is.matrix(x) || !is.numeric(x) || is.complex(x) ||
        !identical(dim(x), c(length(theta0), count)) ||
        any(!is.finite(x)) || any(abs(x) >= prior$bound)) {
      stop("HMAMIS returned invalid proposal draws in batch ", stage,
           if (is.character(batch$reason)) paste0(" (", batch$reason, ")") else "",
           ".", call. = FALSE)
    }
    update <- stage < n_stage
    evaluated <- evaluate(x, stage, update)
    profile <- evaluated$profile
    limit <- .hmamis_profile_limit(stage)
    if (!isTRUE(profile$certified) || length(profile$logK) != count ||
        any(!is.finite(profile$logK)) || length(profile$max_gap) != 1L ||
        !is.finite(profile$max_gap) || profile$max_gap < 0 || profile$max_gap > limit) {
      stop(sprintf("HMAMIS failed profile certification in batch %d.", stage),
           call. = FALSE)
    }
    rownames(x) <- names(theta0)
    learned <- if (update) learn(state, stage, batch, x, evaluated) else NULL
    if (update) state <- learned$state
    history[[stage]] <- list(
      draws = x, proposal = batch$proposal, logK = profile$logK,
      gap = profile$max_gap, plateau = profile$plateau_count,
      rhs = evaluated$rhs, execution = evaluated$execution,
      receipt = c(list(profile = profile$receipt),
                  if (!is.null(learned$receipt)) list(learning = learned$receipt))
    )
    if (isTRUE(verbose)) message("HMAMIS batch ", stage, " of ", n_stage,
                                 " certified (", count, " draws).")
  }

  collect <- function(field) lapply(history, `[[`, field)
  draws <- do.call(cbind, collect("draws"))
  proposals <- collect("proposal")
  logK <- unlist(collect("logK"), use.names = FALSE)
  final <- finish(draws, logK, proposals, counts, history)
  names(final$sparse) <- names(final$ordinary_mean) <- names(theta0)
  .make_hmamis_result(
    theta = final$sparse, draws = draws, ordinary_mean = final$ordinary_mean,
    support = final$support, ordinary_log_weights = final$ordinary_log_weights,
    eq4_log_weights = final$eq4_log_weights, batch = rep(seq_len(n_stage), counts),
    status = "completed", certified = TRUE,
    diagnostics = c(list(
      scheme = sampling$scheme, batch_sizes = counts,
      support_threshold = sampling$support_threshold, tuning = tuning,
      s0 = prior$s0, rhs_tau = prior$tau, parameter_bound = prior$bound,
      slab = prior$slab, profile_gaps = vapply(history, `[[`, 0.0, "gap"),
      plateau_count = vapply(history, `[[`, 0L, "plateau"),
      profile_scope = profile$certificate_scope, proposal_history = proposals
    ), final$diagnostics, if (isTRUE(final$record_elapsed)) list(
      elapsed_seconds = proc.time()[["elapsed"]] - started
    ))
  )
}

.hmamis_run_serial <- function(input, theta0, prior, tuning,
                               options, sampling, verbose) {
  draw <- function(state, stage, count) {
    proposal <- .hmamis_proposal(state, prior, sampling$scheme)
    list(draws = .hmamis_proposal_draw(proposal, count, prior),
         proposal = proposal, valid = TRUE)
  }
  evaluate <- function(x, stage, update) {
    scalar_count <- length(x)
    plan <- .hdel_density_parallel_plan(sampling$parallel, scalar_count, scalar_count < 1024L,
                                       "small_rhs_quadrature_workload")
    rhs <- .hmamis_rhs_log_density(x, prior, activity = update,
                                  workers = plan$planned_workers)
    plan$used_workers <- attr(rhs, "rhs_workers_used", exact = TRUE) %||% 1L
    plan$actual_reason <- if (plan$used_workers < plan$planned_workers) {
      "task_or_native_runtime_limit"
    } else "as_planned"
    attr(rhs, "rhs_workers_used") <- NULL
    activity <- attr(rhs, "activity", exact = TRUE)
    attr(rhs, "activity") <- NULL
    if (any(!is.finite(rhs))) {
      stop("HMAMIS generated a draw without a finite RHS density.", call. = FALSE)
    }
    rownames(x) <- names(theta0)
    profile <- .hmamis_profile_batch(input, x, tuning, stage, options)
    profile$certified <- TRUE
    list(profile = profile, rhs = rhs, activity = activity, execution = plan)
  }
  learn <- function(state, stage, batch, x, evaluated) {
    weights <- .hmamis_normalize(evaluated$profile$logK -
      .hmamis_proposal_log_ratio(batch$proposal, x, evaluated$rhs))
    list(state = .hmamis_proposal_update(x, exp(weights), prior, state,
      activity = matrix(evaluated$activity, nrow(x), ncol(x))))
  }
  finish <- function(draws, logK, proposals, counts, history) {
    log_prior <- do.call(cbind, lapply(history, `[[`, "rhs"))
    log_counts <- log(as.double(counts)) - log(ncol(draws))
    log_ratios <- vapply(seq_along(counts), function(stage) {
      log_counts[stage] + .hmamis_proposal_log_ratio(proposals[[stage]], draws, log_prior)
    }, numeric(ncol(draws)))
    dim(log_ratios) <- c(ncol(draws), length(counts))
    log_mixture <- apply(log_ratios, 1L, .hmamis_log_sum_exp)
    ordinary <- .hmamis_normalize(logK - log_mixture)
    ordinary_mean <- .hmamis_row_weighted_mean(draws, ordinary)
    support <- which(abs(ordinary_mean) > sampling$support_threshold)
    eq4 <- ordinary
    theta <- numeric(nrow(draws))
    if (length(support)) {
      eq4 <- .hmamis_normalize(ordinary - colSums(log_prior[support, , drop = FALSE]))
      theta[support] <- .hmamis_row_weighted_mean(draws[support, , drop = FALSE], eq4)
    }
    list(sparse = theta, ordinary_mean = ordinary_mean, support = support,
         ordinary_log_weights = ordinary, eq4_log_weights = eq4,
         diagnostics = list(density_scope = "checked_double_precision_quadrature",
                            rhs_execution = lapply(history, `[[`, "execution")))
  }
  initial <- .hmamis_pilot(input, theta0, prior$bound, options$pg_fd_relative)
  .hmamis_run_batches(theta0, prior, tuning, sampling, initial,
                       draw, evaluate, learn, finish, verbose)
}

.fit_hmamis <- function(object, theta0, tuning, prior, control, seed,
                        start_strategy, start_control, solveropt, verbose) {
  sampling <- .hmamis_control(control)
  input <- .hmamis_moment_input(.problem_moment_fun(object), theta0)
  snapshot <- .fit_moment_snapshot(input$anchor)
  rhs <- .resolve_hmamis_prior(prior, nrow(input$anchor), length(theta0))
  options <- .as_legacy_solver_options(control, solveropt)
  reason <- .hmamis_native_proposal_reason(rhs, sampling$batch_sizes,
                                          model_box = !is.null(.problem_bound(object)))
  if (is.null(reason)) {
    result <- .with_hmamis_coverage_rng(seed, .hmamis_run_moment_coverage(
      input, theta0, rhs, tuning, options, sampling, verbose
    ))
  } else {
    result <- .with_sampling_rng(seed, .hmamis_run_serial(
      input, theta0, rhs, tuning, options, sampling, verbose
    ))
    result$value@diagnostics$proposal_scope <- "compact"
    result$value@diagnostics$proposal_reason <- reason
  }
  result$value@diagnostics$engine <- "moment_based"
  result$value@diagnostics$start <- c(list(
    requested_strategy = start_strategy, seed_source = object@theta0_source,
    seed = theta0, actual = theta0, status = "hmamis_proposal_seed"
  ), result$value@diagnostics$start)
  fit <- .attach_sampling_rng(result$value, result$provenance)
  .attach_fit_configuration(
    fit, object, tuning, multiplier_penalty = Penalty("L1"),
    anchor = theta0, snapshot = snapshot
  )
}
