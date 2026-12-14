# Proposal helpers are loaded from the installed package, not the workspace.
.hmamis_proposal_helpers <- function(files) {
  root <- system.file("hmamis-coverage", "proposal", package = "HDEL", mustWork = TRUE)
  ns <- new.env(parent = baseenv())
  for (file in files) sys.source(file.path(root, file), envir = ns)
  ns
}

.hmamis_coverage_proposal_activity <- function(ctx, draws) {
  cfg <- ctx$cfg
  if (is.null(ctx$exact_activity)) {
    prior <- ctx$ns$sbpel_make_prior("regularized_horseshoe", 1L,
                                    parameter_bound = cfg$B,
                                    tau = cfg$tau, slab = cfg$slab)
    ctx$exact_activity <- ctx$ns$sbpel_make_scale_mixture_activity(prior, cfg$n)
  }
  exact <- ctx$exact_activity
  if (is.null(ctx$activity_table)) {
    nodes <- exp(seq(log(1e-12), log(cfg$B), length.out = 241L))
    for (step in seq_len(5L)) {
      midpoint <- exp((log(utils::head(nodes, -1L)) + log(nodes[-1L])) / 2)
      scores <- as.numeric(exact(matrix(nodes, nrow = 1L)))
      midpoint_score <- as.numeric(exact(matrix(midpoint, nrow = 1L)))
      discrepancy <- abs(midpoint_score - (scores[-1L] + utils::head(scores, -1L)) / 2)
      if (max(discrepancy) <= 1e-3) break
      nodes <- sort(unique(c(nodes, midpoint[discrepancy > 1e-3])))
    }
    if (max(discrepancy) > 1e-3) {
      stop("The joint-coverage RHS activity interpolation did not pass its midpoint check.",
           call. = FALSE)
    }
    ctx$activity_table <- list(
      x = nodes, score = scores,
      maximum_observed_validation_discrepancy = max(discrepancy),
      metadata = list(information = cfg$n, tau = cfg$tau, s0 = cfg$s0,
                      slab = cfg$slab, B = cfg$B)
    )
  }
  stopifnot(is.matrix(draws), nrow(draws) == cfg$p, all(is.finite(draws)))
  table <- ctx$activity_table
  x <- abs(as.numeric(draws))
  inside <- x >= min(table$x) & x <= max(table$x)
  value <- numeric(length(x))
  if (any(inside)) {
    value[inside] <- stats::approx(log(table$x), table$score, xout = log(x[inside]),
                                   ties = "ordered")$y
  }
  outside <- !inside & x > 0
  if (any(outside)) value[outside] <- as.numeric(exact(matrix(x[outside], nrow = 1L)))
  stopifnot(all(is.finite(value)), all(value >= 0 & value <= 1))
  matrix(value, nrow = nrow(draws), ncol = ncol(draws))
}
