
.sbpel_prior_positive_scalar <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value <= 0) {
    stop(name, " must be one finite positive number.", call. = FALSE)
  }
  as.numeric(value)
}

.sbpel_prior_integer <- function(value, name, minimum = 0L) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < minimum || value != floor(value) ||
      value > .Machine$integer.max) {
    stop(name, " must be one representable integer >= ", minimum, ".",
         call. = FALSE)
  }
  as.integer(value)
}

.sbpel_prior_softplus <- function(x) {
  out <- numeric(length(x))
  positive <- x > 0
  out[positive] <- x[positive] + log1p(exp(-x[positive]))
  out[!positive] <- log1p(exp(x[!positive]))
  out
}

.sbpel_prior_log_sd <- function(log_local_scale, family, tau, slab) {
  if (identical(family, "horseshoe")) return(log(tau) + log_local_scale)
  log(slab) - 0.5 * .sbpel_prior_softplus(
    2 * (log(slab) - log(tau) - log_local_scale)
  )
}

.sbpel_prior_quadrature <- function(fun, lower, upper, label,
                                    rel.tol = 1e-9, abs.tol = 1e-11) {
  result <- tryCatch(
    stats::integrate(fun, lower = lower, upper = upper,
                     subdivisions = 1000L, rel.tol = rel.tol,
                     abs.tol = abs.tol, stop.on.error = FALSE),
    error = function(error) error
  )
  if (inherits(result, "error")) {
    stop(label, " quadrature failed: ", conditionMessage(result), call. = FALSE)
  }
  if (!identical(result$message, "OK") || !is.finite(result$value) ||
      !is.finite(result$abs.error) || result$value < 0) {
    stop(label, " quadrature did not certify a finite non-negative integral: ",
         result$message, call. = FALSE)
  }
  result
}

.sbpel_prior_mixture_log_density <- function(x, family, tau, slab) {
  stopifnot(length(x) == 1L, is.finite(x), x != 0)
  log_abs_x <- log(abs(x))
  log_kernel <- function(z) {
    out <- rep(-Inf, length(z))
    finite <- is.finite(z)
    if (!any(finite)) return(out)
    zz <- z[finite]
    log_sd <- .sbpel_prior_log_sd(zz, family, tau, slab)
    log_ratio <- log_abs_x - log_sd
    squared_ratio <- exp(2 * log_ratio)
    log_cosh <- abs(zz) + log1p(exp(-2 * abs(zz))) - log(2)
    values <- -0.5 * log(2 * pi) - log_sd - 0.5 * squared_ratio -
      log(pi) - log_cosh
    values[is.nan(values)] <- -Inf
    out[finite] <- values
    out
  }
  peak <- log_abs_x - log(tau)
  splits <- c(0, peak)
  if (identical(family, "regularized_horseshoe")) {
    splits <- c(splits, log(slab) - log(tau))
  }
  splits <- sort(unique(splits[is.finite(splits)]))
  candidates <- unique(c(splits, splits - 1, splits + 1,
                         if (length(splits) > 1L) {
                           (utils::head(splits, -1L) + utils::tail(splits, -1L)) / 2
                         } else numeric()))
  shift <- max(log_kernel(candidates))
  if (!is.finite(shift)) {
    stop("Mixture density is outside the supported floating-point quadrature ",
         "range at this nonzero coefficient; no density floor was substituted.",
         call. = FALSE)
  }
  integrand <- function(z) exp(log_kernel(z) - shift)
  endpoints <- c(-Inf, splits, Inf)
  results <- lapply(seq_len(length(endpoints) - 1L), function(i) {
    .sbpel_prior_quadrature(integrand, endpoints[i], endpoints[i + 1L],
                            "Nonzero marginal density", rel.tol = 1e-8,
                            abs.tol = 1e-10)
  })
  total <- sum(vapply(results, `[[`, numeric(1), "value"))
  error <- sum(vapply(results, `[[`, numeric(1), "abs.error"))
  if (!(total > 0) || !is.finite(total) || error > 5e-6 * total) {
    stop("Nonzero marginal-density quadrature is insufficiently accurate; ",
         "no success or density floor was substituted.", call. = FALSE)
  }
  shift + log(total)
}

sbpel_make_prior <- function(family, dimension, parameter_bound = 5,
                             rate = 1, tau = 0.1, slab = 1,
                             log_density_at_zero = 0) {
  if (!is.character(family) || length(family) != 1L || is.na(family)) {
    stop("family must identify laplace, horseshoe or regularized_horseshoe.",
         call. = FALSE)
  }
  aliases <- c(laplace = "laplace", lasso = "laplace",
               horseshoe = "horseshoe", standard_horseshoe = "horseshoe", hs = "horseshoe",
               regularized_horseshoe = "regularized_horseshoe",
               regularizedhorseshoe = "regularized_horseshoe",
               rhs = "regularized_horseshoe")
  key <- tolower(gsub("[- ]", "_", family))
  if (!key %in% names(aliases)) stop("Unsupported prior family.", call. = FALSE)
  family <- unname(aliases[[key]])
  dimension <- .sbpel_prior_integer(dimension, "dimension", 1L)
  parameter_bound <- .sbpel_prior_positive_scalar(parameter_bound, "parameter_bound")
  rate <- .sbpel_prior_positive_scalar(rate, "rate")
  tau <- .sbpel_prior_positive_scalar(tau, "tau")
  slab <- .sbpel_prior_positive_scalar(slab, "slab")
  if (!is.numeric(log_density_at_zero) || length(log_density_at_zero) != 1L ||
      is.na(log_density_at_zero) || !is.finite(log_density_at_zero)) {
    stop("log_density_at_zero must be one finite a.e. representative value.",
         call. = FALSE)
  }
  if (identical(family, "laplace")) {
    normalization <- -expm1(-rate * parameter_bound)
    normalization_error <- 0
  } else {
    # lambda = tan(t) makes half-Cauchy mixing uniform; integrate conditional CDF mass.
    mass <- function(t) {
      local <- tan(t)
      sd <- exp(.sbpel_prior_log_sd(log(local), family, tau, slab))
      2 * stats::pnorm(parameter_bound / sd) - 1
    }
    normalized <- .sbpel_prior_quadrature(
      mass, 0, pi / 2, "Bounded prior normalization"
    )
    normalization <- (2 / pi) * normalized$value
    normalization_error <- (2 / pi) * normalized$abs.error
  }
  if (!is.finite(normalization) || normalization <= 0 ||
      normalization > 1 + 1e-8 || normalization_error > 1e-6 * normalization) {
    stop("Bounded prior normalization is not numerically certified.", call. = FALSE)
  }
  if (!identical(family, "laplace") && normalization < 1e-8) {
    stop("This debugging rejection sampler requires bounded mixture mass >= 1e-8; ",
         "choose a less extreme tau/bound configuration.", call. = FALSE)
  }
  log_normalization <- log(normalization)
  log_univariate_density <- function(x) {
    if (!is.numeric(x) || anyNA(x)) stop("Coefficients must be numeric without NA/NaN.", call. = FALSE)
    out <- rep(-Inf, length(x))
    inside <- is.finite(x) & abs(x) <= parameter_bound
    if (identical(family, "laplace")) {
      out[inside] <- log(rate) - log(2) - rate * abs(x[inside]) - log_normalization
    } else {
      zero <- inside & x == 0
      # Use a finite representative only at the singular point zero.
      out[zero] <- log_density_at_zero
      nonzero <- which(inside & x != 0)
      if (length(nonzero)) {
        out[nonzero] <- vapply(x[nonzero], function(value) {
          .sbpel_prior_mixture_log_density(value, family, tau, slab) - log_normalization
        }, numeric(1))
      }
    }
    out
  }
  log_density <- function(theta) {
    if (!is.numeric(theta) || length(theta) != dimension || !is.null(dim(theta))) {
      stop("theta must be a numeric vector of the declared dimension.", call. = FALSE)
    }
    sum(log_univariate_density(theta))
  }
  log_signal_density <- function(draws, S) {
    if (is.numeric(draws) && is.null(dim(draws))) draws <- matrix(draws, ncol = 1L)
    if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) != dimension || anyNA(draws)) {
      stop("draws must be a numeric p-by-N matrix without NA/NaN.", call. = FALSE)
    }
    if (!is.numeric(S) || anyNA(S) || any(!is.finite(S)) ||
        any(S != floor(S)) || any(S < 1 | S > dimension) || anyDuplicated(S)) {
      stop("S must contain distinct valid integer coordinate indices.", call. = FALSE)
    }
    if (!length(S)) return(rep(0, ncol(draws)))
    selected <- draws[as.integer(S), , drop = FALSE]
    densities <- matrix(log_univariate_density(as.numeric(selected)), nrow = length(S))
    colSums(densities)
  }
  draw_prior <- function(N) {
    N <- .sbpel_prior_integer(N, "N", 0L)
    if (N == 0L) return(matrix(numeric(), nrow = dimension, ncol = 0L))
    size <- as.double(dimension) * N
    if (size > 1e6) stop("This debugging prior sampler is limited to 1e6 scalar draws per call.", call. = FALSE)
    size <- as.integer(size)
    if (identical(family, "laplace")) {
      absolute <- -log1p(-stats::runif(size) * normalization) / rate
      signs <- ifelse(stats::runif(size) < .5, -1, 1)
      return(matrix(signs * absolute, nrow = dimension, ncol = N))
    }
    output <- numeric(size)
    filled <- 0L
    attempted <- 0
    maximum_attempts <- min(1e7, max(10000, ceiling(50 * size / normalization)))
    while (filled < size) {
      count <- min(maximum_attempts - attempted,
                   max(64L, ceiling(1.2 * (size - filled) / normalization)))
      if (count < 1) stop("Bounded mixture rejection sampling exhausted its debug budget.", call. = FALSE)
      log_local <- log(tan(pi * stats::runif(count) / 2))
      log_sd <- .sbpel_prior_log_sd(log_local, family, tau, slab)
      # Draw standard normals so invalid mixture scales can be rejected.
      candidate <- stats::rnorm(count) * exp(log_sd)
      accepted <- candidate[is.finite(candidate) & abs(candidate) <= parameter_bound]
      used <- min(length(accepted), size - filled)
      if (used > 0) output[filled + seq_len(used)] <- accepted[seq_len(used)]
      filled <- filled + used
      attempted <- attempted + count
    }
    matrix(output, nrow = dimension, ncol = N)
  }
  conditional_variance <- if (!identical(family, "laplace")) function(local_scale) {
    if (!is.numeric(local_scale) || anyNA(local_scale) ||
        any(!is.finite(local_scale)) || any(local_scale <= 0)) {
      stop("local_scale must be finite and positive.", call. = FALSE)
    }
    exp(2 * .sbpel_prior_log_sd(log(local_scale), family, tau, slab))
  } else NULL
  structure(list(
    log_density = log_density,
    log_signal_density = log_signal_density,
    sample = draw_prior,
    log_univariate_density = log_univariate_density,
    conditional_variance = conditional_variance,
    metadata = list(
      family = family, dimension = dimension,
      parameter_domain = c(-parameter_bound, parameter_bound),
      parameter_bound = parameter_bound, rate = rate,
      tau = tau, global_scale = "fixed", slab = slab,
      slab_configuration = if (identical(family, "regularized_horseshoe")) "fixed_c" else "not_applicable",
      conditional_variance_upper_bound = if (identical(family, "regularized_horseshoe")) slab^2 else Inf,
      local_scale_distribution = if (identical(family, "laplace")) "not_applicable" else "independent_standard_half_Cauchy",
      local_scale_distribution_scope = "untruncated_mixture; theta-domain conditioning changes accepted latent-scale weights",
      latent_scales_returned = FALSE,
      normalization_per_coordinate = normalization,
      normalization_abs_error = normalization_error,
      log_normalization_product = dimension * log_normalization,
      normalization_method = if (identical(family, "laplace")) "analytic_truncated_Laplace" else "half_Cauchy_arctan_mixture_of_normal_CDF_masses",
      truncation = "product_of_marginal_priors_conditioned_on_abs_theta_le_bound",
      zero_density = if (identical(family, "laplace")) "finite_true_density" else "true_density_diverges; finite_normalized_a.e._representative_at_exact_zero_only",
      normalized_log_density_at_exact_zero = if (identical(family, "laplace")) log_univariate_density(0) else log_density_at_zero,
      density_method = if (identical(family, "laplace")) "analytic" else "infinite_log_local_scale_numerical_quadrature",
      sample_method = if (identical(family, "laplace")) "truncated_inverse_CDF" else "reject_unbounded_true_normal_half_Cauchy_mixture_per_coordinate",
      use_scope = "small_dimensional_debugging; numerical_quadrature_per_nonzero_coordinate",
      max_scalar_samples_per_call = 1e6
    )
  ), class = "sbpel_prior")
}
