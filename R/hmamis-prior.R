.hmamis_rhs_sd <- function(local, tau, slab) {
  slab / sqrt(1 + (slab / (tau * local))^2)
}

.resolve_hmamis_prior <- function(prior, n, p) {
  if (!is(prior, "ELRHSPrior") || prior@dimension != p ||
      prior@s0 < 1L || prior@s0 >= p) {
    stop("HMAMIS requires an RHS prior with the parameter dimension and 1 <= s0 < p.",
         call. = FALSE)
  }
  s0 <- prior@s0
  tau <- s0 / ((p - s0) * sqrt(n))
  slab <- prior@slab
  bound <- prior@parameter_bound
  # Normalize the bounded marginal, not the conditional normal.
  integral <- stats::integrate(
    function(u) {
      sigma <- .hmamis_rhs_sd(tan(pi * u / 2), tau, slab)
      1 - 2 * stats::pnorm(-bound / sigma)
    }, lower = 0, upper = 1, subdivisions = 512L, rel.tol = 1e-11,
    abs.tol = 1e-12
  )
  if (!is.finite(integral$value) || integral$value <= 0 || integral$value > 1 ||
      integral$abs.error > 1e-9 * integral$value) {
    stop("The HMAMIS RHS box normalizer could not be computed at the requested scale.",
         call. = FALSE)
  }
  list(dimension = p, s0 = s0, tau = tau, slab = slab, bound = bound, n = n,
       normalizer = integral$value)
}

.hmamis_rhs_draw <- function(p, N, prior) {
  if (!p || !N) return(matrix(numeric(), p, N))
  out <- numeric(p * N)
  open <- seq_along(out)
  for (attempt in seq_len(100L)) {
    if (!length(open)) break
    sigma <- .hmamis_rhs_sd(
      tan(pi * stats::runif(length(open)) / 2), prior$tau, prior$slab
    )
    draw <- stats::rnorm(length(open)) * sigma
    good <- is.finite(draw) & draw != 0 & abs(draw) < prior$bound
    out[open[good]] <- draw[good]
    open <- open[!good]
  }
  if (length(open)) stop("HMAMIS could not draw from the bounded RHS prior.",
                         call. = FALSE)
  matrix(out, nrow = p, ncol = N)
}

.hmamis_rhs_log_density <- function(x, prior, activity = FALSE, workers = 1L) {
  value <- hmamis_rhs_log_density_cpp(
    as.numeric(x), prior$tau, prior$slab, prior$bound, log(prior$normalizer),
    information = if (activity) prior$n else 0, workers = workers
  )
  if (!is.null(dim(x))) dim(value) <- dim(x)
  value
}
