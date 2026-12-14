# Working moment geometry shapes the proposal, not the target.
.hmamis_moment_geometry <- function(input, theta0, tuning, bound) {
  p <- length(theta0)
  M <- input$anchor
  n <- nrow(M)
  m <- colMeans(M)
  D <- tuning^2 + colMeans(sweep(M, 2L, m)^2) / n
  if (any(!is.finite(D) | D <= 0)) {
    stop("HMAMIS could not scale the working moment matrix at theta0.", call. = FALSE)
  }
  B <- matrix(0, ncol(M), p)
  for (j in seq_len(p)) {
    h <- min(.Machine$double.eps^(1 / 3) * (1 + abs(theta0[j])),
             (bound - abs(theta0[j])) / 2)
    left <- right <- theta0
    left[j] <- theta0[j] - h
    right[j] <- theta0[j] + h
    if (left[j] >= theta0[j] || left[j] <= -bound) left[j] <- theta0[j]
    if (right[j] <= theta0[j] || right[j] >= bound) right[j] <- theta0[j]
    if (left[j] == right[j]) next
    L <- if (left[j] == theta0[j]) M else input$evaluate(left)
    R <- if (right[j] == theta0[j]) M else input$evaluate(right)
    B[, j] <- colMeans(L - R) / (right[j] - left[j])
  }
  A <- sweep(B, 1L, sqrt(D), "/")
  curvature <- colSums(A^2)
  u <- drop(crossprod(A, m / sqrt(D)))
  if (any(!is.finite(curvature)) || any(!is.finite(u))) {
    stop("HMAMIS could not form finite working moment sensitivities.", call. = FALSE)
  }
  sensitivity <- sqrt(curvature)
  valid <- sensitivity > 64 * .Machine$double.eps * max(sensitivity)
  marginal <- abs(u) / sqrt(pmax(curvature, 1e-30))
  rank <- order(!valid, -marginal, seq_len(p))
  complete <- integer()
  if (sum(valid) >= 9L) {
    ridge <- max(1e-12, 1e-7 * mean(curvature))
    core <- sort(utils::head(rank, 6L))
    PC <- crossprod(A, A[, core, drop = FALSE])
    Q <- chol2inv(chol(PC[core, , drop = FALSE] + diag(ridge, 6L)))
    conditional <- abs(u - drop(PC %*% Q %*% u[core])) /
      sqrt(pmax(curvature - rowSums((PC %*% Q) * PC), ridge))
    supplement <- order(!valid, -conditional, seq_len(p))
    complete <- sort(c(core, utils::head(supplement[!supplement %in% core], 3L)))
  }
  list(p = p, scale = sqrt(D), jacobian = A, rank = rank, complete9 = complete,
       sensitive = sum(valid))
}

.hmamis_moment_covariance <- function(geometry, index, previous, ns) {
  W <- crossprod(geometry$jacobian[, index, drop = FALSE])
  d <- length(index)
  diag(W) <- diag(W) + (7 - 2) / (7 * (2 / 4)^2)
  diag(W) <- diag(W) + max(1e-12, 1e-7 * mean(diag(W)))
  C <- chol2inv(chol(W))
  C <- ns$student_t_project_covariance((C + t(C)) / 2, d, 1e-6, .25)$value
  if (!is.null(previous)) {
    x <- previous$draws[index, , drop = FALSE]
    w <- previous$weights
    Z <- sweep(x, 1L, drop(x %*% w), "-")
    C <- ns$student_t_project_covariance(.7 * C + .3 * tcrossprod(sweep(Z, 2L, sqrt(w), "*")),
                                    d, 1e-6, .25)$value
  }
  C
}

.hmamis_moment_proposal <- function(geometry, state, prior, scheme, ns) {
  p <- geometry$p
  B <- prior$metadata$parameter_bound
  rank <- geometry$rank
  dynamic <- if (is.null(state$previous)) {
    if (any(state$center != 0)) order(-abs(state$center), seq_len(p)) else rank
  } else order(-state$score, match(seq_len(p), rank), seq_len(p))
  k <- if (scheme == "soft") 12L else max(1L, as.integer(.05 * p))
  block <- function(ix, size) sort(utils::head(ix, size))
  blocks <- list(block(dynamic, k), block(rank, 12L), block(rank, 6L),
                 block(rank, 9L), block(rank, 12L))
  centers <- c(list(state$center), rep(list(state$work), 4L))
  roles <- c("posterior_ranked", "working_anchor", "moment_rank6", "moment_rank9", "moment_rank12")
  soft_part <- function(index, center, role) ns$piv_component(
    role, index, center, state$score,
    .hmamis_moment_covariance(geometry, index, state$previous, ns), rep(.01, p), list(p = p, B = B))
  hard_part <- function(index, center, role) {
    center <- ns$csj_clip(center, B)
    jac <- 1 - (center[index] / B)^2
    C <- .hmamis_moment_covariance(geometry, index, state$previous, ns) / outer(jac, jac)
    list(base = ns$student_t_component(index, B * atanh(center / B), C, p = p, df = 7,
      covariance_floor = 1e-6, covariance_ceiling = 4, location_bound = 1.5 * B,
      inactive_scale = .03, inactive_scale_bounds = c(1e-5, 2), name = role))
  }
  part <- if (scheme == "soft") soft_part else hard_part
  parent <- list(schema = if (scheme == "soft") "SOFT_CONTINUOUS_JOINT" else
    "STRICT_PRIOR_MATCHED_ACTIVE_T_V1", p = p, B = B, df = 7L, defensive = .05,
    weights = rep(.2, 5L), category_weights = c(.05, rep(.95 * .2, 5L)),
    activity_r = state$score, true_prior = prior,
    components = Map(part, blocks, centers, roles))
  if (scheme == "soft") parent$components[[1L]]$coordinate_a <- .001 + .949 * state$score^4
  if (!length(geometry$complete9)) return(parent)

  cover <- soft_part(geometry$complete9, state$work, "moment_coverage")
  d <- ns$ps_dictionary(cover, state$score)
  dictionary <- list(schema = "STRICT_PRIOR_MATCHED_ACTIVE_T_V1", p = p, B = B,
    category_weights = c(.05, .95 * d$weights), defensive = .05, weights = d$weights,
    components = lapply(d$parts, function(part) list(base = part)),
    dictionary = d, source_location9 = as.numeric(cover$base$location), true_prior = prior)
  list(schema = "JOINT_COVERAGE_ALPHA_MIX_V1", p = p, B = B, mode = scheme,
       parent_schema = parent$schema, parent_q = parent, dictionary_q = dictionary,
       coverage_alpha = .5, outer_weights = c(.5, .5), activity_r = state$score)
}

.hmamis_moment_learn <- function(geometry, state, x, learning, input, clip) {
  # Propose with the cached Jacobian; accept using actual moments.
  rank <- order(-learning$score, match(seq_len(geometry$p), geometry$rank), seq_len(geometry$p))
  index <- sort(union(utils::head(rank, 12L), geometry$complete9))
  J <- geometry$jacobian[, index, drop = FALSE]
  weighted <- function(theta) colMeans(input$evaluate(stats::setNames(theta, rownames(x)))) /
    geometry$scale
  before <- weighted(state$work)
  initial_loss <- sum(before^2)
  H <- crossprod(J)
  ridge <- max(1e-12, 1e-6 * mean(diag(H)))
  move <- drop(chol2inv(chol(H + diag(ridge, length(index)))) %*% crossprod(J, before))
  step <- 0
  if (is.finite(initial_loss) && all(is.finite(move))) {
    for (alpha in c(1, .5, .25)) {
      candidate <- state$work
      candidate[index] <- clip(candidate[index] + alpha * move)
      if (identical(candidate, state$work)) next
      loss <- sum(weighted(candidate)^2)
      if (is.finite(loss) && loss < initial_loss - 1e-10 * (1 + initial_loss)) {
        state$work <- candidate
        step <- alpha
        break
      }
    }
  }
  state$center <- clip(.75 * state$work + .25 * learning$ordinary)
  state$score <- learning$score
  state$previous <- list(draws = x, weights = learning$ordinary_weights)
  list(state = state, step = step)
}

.hmamis_native_proposal_reason <- function(prior, counts, model_box = FALSE) {
  if (getRversion() < "3.6.0" || !hmamis_rhs_native_available()) {
    return("native_precision_unavailable")
  }
  if (prior$slab != 1 || (!model_box && prior$bound != 4)) return("custom_rhs_prior")
  if (model_box && (prior$bound <= prior$slab || prior$bound > 100 ||
                    prior$tau < 1e-12 || prior$tau >= prior$bound)) {
    return("rhs_box_outside_native_range")
  }
  if (as.double(prior$dimension) * max(counts) > 1e6) return("large_batch")
  NULL
}

.hmamis_run_moment_coverage <- function(input, theta0, prior, tuning, options, sampling, verbose) {
  counts <- sampling$batch_sizes
  n <- nrow(input$anchor)
  p <- length(theta0)
  geometry <- .hmamis_moment_geometry(input, theta0, tuning, prior$bound)
  ns <- .hmamis_proposal_helpers(c("student.R", "coverage-anchor.R", "coverage-dictionary.R",
                                 "coverage.R", "prior-matched.R", "soft.R", "rhs.R", "activity.R"))
  density_plan <- .hdel_density_parallel_plan(sampling$parallel, sum(counts),
    as.double(p) * sum(counts) < 2^15, "small_rhs_cache_workload")
  numerics <- list(rhs = .hmamis_coverage_prior_cache(prior, density_plan),
                   execution = density_plan)
  rhs <- ns$sbpel_make_prior("regularized_horseshoe", dimension = p, parameter_bound = prior$bound,
                             tau = prior$tau, slab = prior$slab)
  activity_context <- new.env(parent = emptyenv())
  activity_context$ns <- ns
  activity_context$cfg <- list(B = prior$bound, n = n, p = p, tau = prior$tau,
                               s0 = prior$s0, slab = prior$slab)
  calculator <- .hmamis_interval_calculator(n)
  profile_plan <- .hmamis_profile_parallel_plan(input, counts, sampling$parallel)
  profile_state <- new.env(parent = emptyenv())
  profile_state$disabled <- FALSE
  profile_state$verified <- FALSE
  repair <- .hmamis_interval_calculator(n, repair_only = TRUE)
  clip <- function(theta) ns$csj_clip(theta, prior$bound)
  pilot_center <- clip(theta0)
  initial <- list(center = pilot_center, work = pilot_center, score = numeric(p))
  export <- function(q) if (ns$csj_schema(q)) ns$csj_export(q) else ns$strict_ratio_export(q)
  sample <- function(q, count, compute_logq = FALSE) {
    if (ns$csj_schema(q)) ns$csj_sample(q, count, compute_logq) else
      ns$strict_ratio_sample(q, count, compute_logq)
  }
  draw <- function(state, stage, count) {
    q <- .hmamis_moment_proposal(geometry, state, rhs, sampling$scheme, ns)
    packet <- if (ns$jcd_schema(q)) ns$jcd_sample(q, count, sample) else sample(q, count)
    list(draws = packet$draws, valid = packet$valid, reason = packet$reason,
         proposal = if (ns$jcd_schema(q)) ns$jcd_export(q, export) else export(q))
  }
  evaluate <- function(x, stage, update) {
    started <- proc.time()[["elapsed"]]
    rownames(x) <- names(theta0)
    buffered <- if (profile_plan$planned_workers > 1L && !profile_state$disabled && ncol(x) > 1L) {
      .hmamis_buffered_proofs(profile_plan, profile_state, repair)
    } else NULL
    profile <- .hmamis_profile_batch(input, x, tuning, stage, options,
                                     details = TRUE, certify = calculator,
                                     buffered = buffered$factory)
    receipt <- profile[c("lower", "upper", "gap", "certified", "fallback_count")]
    receipt$elapsed_seconds <- proc.time()[["elapsed"]] - started
    t <- buffered$telemetry
    receipt$parallel <- profile_plan
    receipt$parallel$planned_workers <- if (is.null(t)) 1L else min(profile_plan$planned_workers, ncol(x))
    receipt$parallel$used_workers <- t$used %||% 1L
    receipt$parallel$candidate_workers <- t$candidate_used %||% 1L
    receipt$parallel$proof_workers <- t$proof_used %||% 1L
    receipt$parallel$native_candidate_seconds <- t$candidate_s %||% 0
    receipt$parallel$native_proof_seconds <- t$proof_s %||% 0
    if (profile_state$disabled) receipt$parallel$reason <- profile_state$reason
    profile$certified <- TRUE
    profile$receipt <- receipt
    list(profile = profile)
  }
  learn <- function(state, stage, batch, x, evaluated) {
    previous <- .hmamis_coverage_weights(numerics, list(batch$proposal), x, ncol(x),
      evaluated$profile$logK, stage, activity = .hmamis_coverage_proposal_activity(activity_context, x),
      scheme = sampling$scheme, J = floor(.05 * p))
    updated <- .hmamis_moment_learn(geometry, state, x, previous, input, clip)
    previous$receipt$working_step <- updated$step
    list(state = updated$state, receipt = previous$receipt)
  }
  finish <- function(draws, logK, proposals, counts, history) {
    final <- .hmamis_coverage_weights(numerics, proposals, draws, counts, logK, length(counts),
      threshold = sampling$support_threshold, scheme = sampling$scheme)
    rhs_work <- hmamis_rhs_query_trial(numerics$rhs, numeric())
    final$receipt$parallel$direct_workers_used <- rhs_work$peak_direct_workers
    final$receipt$cache$fit_direct <- rhs_work[c("direct_integrations", "prefetched_integrations",
      "prefetch_reuses", "exact_reuses", "exact_entries")]
    list(sparse = final$sparse, ordinary_mean = final$ordinary, support = final$support,
         ordinary_log_weights = .hmamis_normalize(final$ordinary_log_weights),
         eq4_log_weights = .hmamis_normalize(final$reweighted_log_weights), record_elapsed = TRUE,
         diagnostics = list(
           proposal_scope = if (length(geometry$complete9)) "six_of_nine_coverage" else "without_coverage",
           proposal_reason = if (length(geometry$complete9)) "eligible" else "insufficient_local_sensitivity",
           sensitive_coordinates = geometry$sensitive,
           start = list(proposal_center = stats::setNames(pilot_center, names(theta0)),
                        center_projected = any(pilot_center != theta0)),
           density_scope = "native_prior_relative_full_proposal_mixture",
           stage_receipts = lapply(history, `[[`, "receipt"), final_receipt = final$receipt,
           numerical_backend = "R_and_Cpp"))
  }
  .hmamis_run_batches(theta0, prior, tuning, sampling, initial,
                       draw, evaluate, learn, finish, verbose)
}
