# Reference-only definitions used by the source regression tests.

.hmamis_reference_proposal_context <- function(U, V, y, nu, model, prior, batch_sizes,
                                        scheme = "soft", theta0 = NULL) {
  scheme <- match.arg(scheme, c("soft", "hard"))
  ns <- .hmamis_proposal_helpers(c(
    "model.R", "model-work.R", "moment-work.R", "student.R", "hard-shape.R",
    "hard-pilot.R", "hard-learn.R", "rhs.R", "activity.R", "prior-matched.R",
    "soft.R", "coverage-anchor.R", "coverage-dictionary.R", "coverage.R",
    "hard-fixed-j.R"
  ))

  if (identical(model, "linear_iv")) model <- "linearIV"
  if (identical(model, "logistic_iv")) model <- "logisticIV"
  data <- ns$sm_data(list(U = U, V = V, y = y, model = model))
  n <- data$n
  p <- data$p
  if (is.null(theta0)) theta0 <- numeric(p)
  if (!is.numeric(theta0) || is.complex(theta0) || !is.null(dim(theta0)) ||
      length(theta0) != p || any(!is.finite(theta0) | abs(theta0) >= 4)) {
    stop("Structured HMAMIS requires a finite starting vector inside the RHS box.",
         call. = FALSE)
  }
  s0 <- prior$s0
  if (p < 12L) {
    stop("The joint-coverage proposal requires at least 12 parameters.",
         call. = FALSE)
  }
  if (length(nu) != 1L || !is.finite(nu) || nu <= 0 ||
      length(s0) != 1L || !is.finite(s0) || s0 != floor(s0) || s0 < 1L || s0 >= p ||
      length(prior$slab) != 1L || !is.finite(prior$slab) || prior$slab <= 0 ||
      !isTRUE(prior$bound == 4) || !length(batch_sizes) ||
      anyNA(batch_sizes) || any(!is.finite(batch_sizes) | batch_sizes < 1 |
                                batch_sizes != as.integer(batch_sizes))) {
    stop("Invalid joint-coverage proposal inputs, prior, or batch sizes.", call. = FALSE)
  }
  if ((as.double(p) * max(batch_sizes)) > 1e6) {
    stop("The joint-coverage RHS sampler supports at most one million scalars per batch.",
         call. = FALSE)
  }

  cfg <- list(
    model = model, n = n, p = p, r = data$r, nu = as.numeric(nu),
    prior = "RHS", s0 = as.integer(s0), prior_s0 = as.integer(s0),
    tau = s0 / ((p - s0) * sqrt(n)), slab = as.numeric(prior$slab), B = 4,
    rate = 10, hs_mode = scheme, activity_mode = scheme,
    hs_J = as.integer(0.05 * p), hs_reference_s0 = 12L,
    hs_reference_family = "BASE", hs_reference_center_rule = "RAW",
    hs_reference_nu_factor = 1, hs_component_weights = c(0.75, 0.25),
    hs_defensive = 0.05, hs_spike_weight = 0.98, hs_covariance_floor = 1e-6,
    hs_covariance_ceiling = 0.25, hs_empirical_weight = 0.3,
    hs_moment_only = FALSE, joint_coverage_alpha = 0.5,
    stage_N = as.integer(batch_sizes)
  )
  true_prior <- ns$sbpel_make_prior(
    "regularized_horseshoe", dimension = p, parameter_bound = cfg$B,
    tau = cfg$tau, slab = cfg$slab, rate = cfg$rate, log_density_at_zero = 0
  )
  geometry <- ns$sm_zero_geometry(data)
  work <- list(
    prior = true_prior, guide = numeric(p), Gram = geometry$Gram,
    information = geometry$information, work = ns$sm_work_context(data),
    is_mock = FALSE, geometry_input = data
  )
  ctx <- new.env(parent = emptyenv())
  ctx$ns <- ns
  ctx$cfg <- cfg
  ctx$work <- work
  ctx$score <- numeric(p)
  # Clip only the pilot center, not the seed or draws.
  ctx$center <- ns$csj_clip(theta0)
  ctx$active <- integer()
  ctx$last_stage <- 0L
  ctx
}

.hmamis_reference_proposal_prepare <- function(ctx, stage) {
  stopifnot(length(stage) == 1L, stage == ctx$last_stage + 1L,
            stage <= length(ctx$cfg$stage_N))
  cfg <- ctx$cfg
  ns <- ctx$ns
  mode <- cfg$hs_mode
  args <- list(
    score = ctx$score, mode = mode, center = ctx$center, work_active = ctx$active,
    ctx = ctx$work, cfg = cfg, last_batch = ctx$last_batch,
    last_estimate = ctx$last_estimate, stage = stage - 1L
  )
  if (identical(mode, "soft")) {
    parent <- do.call(ns$csj_make_q, args)
  } else {
    builder <- if (stage == 1L) ns$hs_make_q else ns$reference_hard_make_q
    parent <- ns$strict_ratio_wrap(do.call(builder, args), cfg)
    if (stage == 1L && (cfg$hs_J > 0L || any(ctx$center != 0))) {
      parent <- ns$h0_repair_parent(
        parent, ctx$score, ctx$work, cfg, NULL, NULL, center = ctx$center
      )
    }
  }
  q <- ns$jcd_make_q(parent, ctx$score, mode, ctx$work, cfg,
                     ctx$last_batch, ctx$last_estimate, stage - 1L,
                     initial_center = ctx$center)
  exported <- ns$jcd_export(q, function(child) {
    if (ns$csj_schema(child)) ns$csj_export(child) else ns$strict_ratio_export(child)
  })
  q$parent_q$true_prior <- q$dictionary_q$true_prior <- q$true_prior <- NULL
  list(q = q, exported = exported, stage = stage)
}

.hmamis_reference_proposal_draw <- function(ctx, prepared, N) {
  stopifnot(prepared$stage == ctx$last_stage + 1L,
            identical(as.integer(N), ctx$cfg$stage_N[prepared$stage]))
  ns <- ctx$ns
  q <- prepared$q
  q$true_prior <- q$parent_q$true_prior <- q$dictionary_q$true_prior <- ctx$work$prior
  # Force the seed after RNGkind() to preserve the draw stream.
  refresh_rng <- function(kind, seed) {
    do.call(RNGkind, as.list(kind))
    assign(".Random.seed", as.integer(seed), envir = .GlobalEnv)
  }
  refresh_rng(RNGkind(), get(".Random.seed", envir = .GlobalEnv))
  ns$jcd_sample(q, N, function(child, N, compute_logq) {
    if (ns$csj_schema(child)) {
      ns$csj_sample(child, N, compute_logq)
    } else {
      ns$strict_ratio_sample(child, N, compute_logq)
    }
  })
}

.hmamis_reference_proposal_advance <- function(ctx, stage, batch, learning) {
  cfg <- ctx$cfg
  draws <- batch$draws
  weights <- as.numeric(learning$weights)
  mean <- as.numeric(learning$ordinarymean)
  stopifnot(stage == ctx$last_stage + 1L, isTRUE(batch$valid),
            identical(dim(draws), c(cfg$p, cfg$stage_N[stage])),
            length(weights) == ncol(draws), all(is.finite(weights) & weights >= 0),
            abs(sum(weights) - 1) < 1e-8, length(mean) == cfg$p, all(is.finite(mean)))
  activity <- learning$activity
  if (is.list(activity)) activity <- activity$score
  if (is.null(activity)) activity <- .hmamis_coverage_proposal_activity(ctx, draws)
  if (is.matrix(activity)) activity <- drop(activity %*% weights)
  activity <- as.numeric(activity)
  stopifnot(length(activity) == cfg$p, all(is.finite(activity)),
            all(activity >= -1e-14 & activity <= 1 + 1e-14))
  activity <- pmax(0, pmin(1, activity))
  preliminary <- list(valid = TRUE, weights = weights, ordinarymean = mean)
  work <- if (identical(cfg$hs_mode, "soft")) {
    ctx$ns$csj_work_update
  } else ctx$ns$sm_work_update
  updated <- work(ctx$work, cfg, batch, preliminary, activity, ctx$center,
                  ctx$active, stage)
  ctx$score <- updated$score
  ctx$center <- updated$center
  ctx$active <- updated$active
  ctx$last_stage <- as.integer(stage)
  ctx$last_batch <- list(draws = draws)
  ctx$last_estimate <- preliminary
  invisible(updated)
}

