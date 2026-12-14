
.sbpel_activity_validate_draws <- function(draws, dimension = NULL) {
  if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 1L ||
      any(!is.finite(draws)) || (!is.null(dimension) && nrow(draws) != dimension)) {
    stop("draws must be a finite numeric p-by-N matrix of the declared dimension.", call. = FALSE)
  }
  invisible(TRUE)
}

.sbpel_activity_log_variance <- function(log_local, family, tau, slab) {
  unregularized <- 2 * (log(tau) + log_local)
  if (family == "horseshoe") return(unregularized)
  slab_variance <- 2 * log(slab)
  pmin(slab_variance, unregularized) -
    log1p(exp(-abs(slab_variance - unregularized)))
}

.sbpel_activity_log_logistic <- function(x) {
  -pmax(-x, 0) - log1p(exp(-abs(x)))
}

sbpel_make_scale_mixture_activity <- function(prior, information) {
  if (!is.list(prior)) {
    stop("prior must be an existing sbpel_make_prior HS or fixed-slab RHS object.", call. = FALSE)
  }
  metadata <- prior$metadata
  if (!is.list(metadata) || !is.character(metadata$family) || length(metadata$family) != 1L ||
      !metadata$family %in% c("horseshoe", "regularized_horseshoe") ||
      !is.function(prior$conditional_variance) ||
      length(metadata$dimension) != 1L || !is.finite(metadata$dimension) ||
      metadata$dimension < 1L || metadata$dimension != as.integer(metadata$dimension) ||
      length(metadata$tau) != 1L || !is.finite(metadata$tau) || metadata$tau <= 0 ||
      length(metadata$slab) != 1L || !is.finite(metadata$slab) || metadata$slab <= 0) {
    stop("prior must be an existing sbpel_make_prior HS or fixed-slab RHS object.", call. = FALSE)
  }
  dimension <- as.integer(metadata$dimension)
  if (!is.numeric(information) || !is.null(dim(information)) ||
      !length(information) %in% c(1L, dimension) ||
      any(!is.finite(information)) || any(information <= 0)) {
    stop("information must be a finite positive scalar or length-p vector.", call. = FALSE)
  }
  information <- rep(information, length.out = dimension)
  family <- metadata$family; tau <- metadata$tau; slab <- metadata$slab
  local_check <- exp(c(-2, 0, 2))
  expected_variance <- exp(.sbpel_activity_log_variance(log(local_check), family, tau, slab))
  actual_variance <- prior$conditional_variance(local_check)
  if (!is.numeric(actual_variance) || length(actual_variance) != length(local_check) ||
      any(!is.finite(actual_variance)) || any(actual_variance <= 0) ||
      max(abs(actual_variance / expected_variance - 1)) > 1e-10) {
    stop("The prior conditional-variance function and declared HS/RHS layer differ.", call. = FALSE)
  }

  cache <- new.env(hash = TRUE, parent = emptyenv())
  counters <- new.env(parent = emptyenv())
  counters$requested_coordinates <- 0
  counters$cache_hits <- 0
  counters$zero_coordinates <- 0
  counters$integral_evaluations <- 0
  counters$maximum_estimated_absolute_score_error <- 0
  rel_tol <- 1e-8; abs_tol <- 1e-10

  conditional_score <- function(x, info) {
    if (x == 0) {
      counters$zero_coordinates <- counters$zero_coordinates + 1
      return(0)
    }
    x <- abs(x)
    key <- paste(sprintf("%.17g", x), sprintf("%.17g", info), sep = "/")
    if (exists(key, envir = cache, inherits = FALSE)) {
      counters$cache_hits <- counters$cache_hits + 1
      return(get(key, envir = cache, inherits = FALSE))
    }
    log_x <- log(x); log_info <- log(info)
    # The log-scale half-Cauchy density is 1/(pi*cosh(z)); box mass cancels.
    log_kernel <- function(z) {
      out <- rep(-Inf, length(z))
      finite <- is.finite(z)
      if (!any(finite)) return(out)
      zz <- z[finite]
      log_variance <- .sbpel_activity_log_variance(zz, family, tau, slab)
      quadratic <- exp(2 * log_x - log_variance)
      log_cosh <- abs(zz) + log1p(exp(-2 * abs(zz))) - log(2)
      value <- -.5 * log(2 * pi) - .5 * log_variance - .5 * quadratic -
        log(pi) - log_cosh
      value[is.nan(value)] <- -Inf
      out[finite] <- value
      out
    }
    landmarks <- c(0, log_x - log(tau), -.5 * log_info - log(tau))
    if (family == "regularized_horseshoe") landmarks <- c(landmarks, log(slab) - log(tau))
    landmarks <- sort(unique(landmarks[is.finite(landmarks)]))
    shift_points <- unique(c(landmarks, landmarks - 1, landmarks + 1,
                            landmarks - 3, landmarks + 3))
    shift <- max(log_kernel(shift_points))
    if (!is.finite(shift)) {
      stop("Conditional HS/RHS activity is outside the supported quadrature range.", call. = FALSE)
    }
    integrand <- function(z, numerator) {
      log_value <- log_kernel(z) - shift
      if (numerator) {
        log_variance <- .sbpel_activity_log_variance(z, family, tau, slab)
        log_value <- log_value + .sbpel_activity_log_logistic(log_info + log_variance)
      }
      value <- exp(log_value)
      value[!is.finite(z)] <- 0
      value
    }
    endpoints <- c(-Inf, landmarks, Inf)
    integrate_part <- function(lower, upper, numerator) {
      result <- tryCatch(stats::integrate(function(z) integrand(z, numerator), lower, upper,
        subdivisions = 1000L, rel.tol = rel_tol, abs.tol = abs_tol, stop.on.error = FALSE),
        error = function(error) error)
      if (inherits(result, "error")) {
        stop("Conditional HS/RHS activity quadrature failed: ", conditionMessage(result), call. = FALSE)
      }
      if (!identical(result$message, "OK") || !is.finite(result$value) ||
          !is.finite(result$abs.error) || result$value < 0) {
        stop("Conditional HS/RHS activity quadrature was not certified: ", result$message, call. = FALSE)
      }
      c(value = result$value, error = result$abs.error)
    }
    integrate_ratio_part <- function(numerator) {
      parts <- vapply(seq_len(length(endpoints) - 1L), function(i)
        integrate_part(endpoints[i], endpoints[i + 1L], numerator), numeric(2L))
      rowSums(parts)
    }
    denominator <- integrate_ratio_part(FALSE)
    numerator <- integrate_ratio_part(TRUE)
    if (!(denominator["value"] > 0) || !is.finite(denominator["value"])) {
      stop("Conditional HS/RHS activity has no positive finite normalizer.", call. = FALSE)
    }
    score <- unname(numerator["value"] / denominator["value"])
    error_bound <- unname((numerator["error"] + abs(score) * denominator["error"]) /
      denominator["value"])
    if (!is.finite(score) || !is.finite(error_bound) || error_bound > 1e-7 ||
        score < -1e-10 || score > 1 + 1e-10) {
      stop("Conditional HS/RHS activity ratio is insufficiently accurate or outside [0,1].", call. = FALSE)
    }
    # Clip boundary roundoff only, never a failed integral.
    score <- min(1, max(0, score))
    assign(key, score, envir = cache)
    counters$integral_evaluations <- counters$integral_evaluations + 1
    counters$maximum_estimated_absolute_score_error <- max(
      counters$maximum_estimated_absolute_score_error, error_bound)
    score
  }

  activity <- function(draws) {
    .sbpel_activity_validate_draws(draws, dimension)
    result <- matrix(numeric(length(draws)), nrow = dimension, ncol = ncol(draws),
                     dimnames = dimnames(draws))
    counters$requested_coordinates <- counters$requested_coordinates + length(draws)
    for (j in seq_len(ncol(draws))) for (k in seq_len(dimension)) {
      result[k, j] <- conditional_score(draws[k, j], information[k])
    }
    result
  }
  attr(activity, "metadata") <- list(
    family = family, dimension = dimension, information = information,
    definition = "E[information_k * v(local)/(1 + information_k * v(local)) | theta_k]",
    variance_layer = "same normal-half-Cauchy HS/fixed-slab RHS layer as prior$conditional_variance",
    global_tau = tau, fixed_slab = if (family == "regularized_horseshoe") slab else NA_real_,
    conditional_measure = "normal(theta;0,v(local)) * half-Cauchy(local), normalized at fixed theta",
    theta_box_normalizer = "cancels at any fixed theta inside the prior domain",
    ambient_extension = "outside the theta box, uses the same underlying unbounded-mixture score; bounded [0,1] extension only, not a conditional law under zero prior mass",
    exact_zero = "score zero at exact theta=0; explicit a.e. representative, consistent with limiting score",
    algorithm = "deterministic infinite log-local quadrature with a common log-kernel shift",
    relative_integral_tolerance = rel_tol, absolute_integral_tolerance = abs_tol,
    maximum_estimated_absolute_score_error = 1e-7,
    cache = "per-function deterministic cache keyed by abs(theta) and information",
    use_scope = "small-dimensional activity implementation and checks; quadrature per unique nonzero coordinate/information pair",
    no_auxiliary_simulation = TRUE, no_beta_squared_proxy = TRUE)
  attr(activity, "diagnostics") <- function() {
    list(requested_coordinates = counters$requested_coordinates,
         cache_hits = counters$cache_hits, zero_coordinates = counters$zero_coordinates,
         unique_nonzero_integrals = counters$integral_evaluations,
         maximum_estimated_absolute_score_error = counters$maximum_estimated_absolute_score_error)
  }
  activity
}
