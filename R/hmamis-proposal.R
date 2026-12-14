# The compact proposal uses a single pilot-ranked Student-t block.

.hmamis_proposal_update <- function(draws, weights, prior, old_state, activity) {
  stopifnot(
    is.matrix(draws), nrow(draws) == length(old_state$center),
    ncol(draws) == length(weights),
    all(is.finite(draws)), all(abs(draws) < prior$bound),
    all(is.finite(weights)), all(weights >= 0), sum(weights) > 0
  )
  weights <- as.numeric(weights / sum(weights))
  stopifnot(
    identical(dim(activity), dim(draws)),
    all(is.finite(activity)), all(activity >= 0 & activity <= 1)
  )
  old_state$center <- as.numeric(draws %*% weights)
  old_state$score <- pmin(1, pmax(0, as.numeric(activity %*% weights)))
  old_state$draws <- draws
  old_state$weights <- weights
  old_state
}

.hmamis_proposal_covariance <- function(index, state) {
  d <- length(index)
  covariance <- if (is.null(state$pilot_covariance)) {
    diag(0.01, d)
  } else {
    state$pilot_covariance[index, index, drop = FALSE]
  }
  if (!is.null(state$draws)) {
    deviations <- sweep(state$draws[index, , drop = FALSE], 1L,
                        state$center[index], "-")
    empirical <- tcrossprod(sweep(deviations, 2L, sqrt(state$weights), "*"))
    covariance <- 0.7 * covariance + 0.3 * empirical
  }
  eig <- eigen((covariance + t(covariance)) / 2, symmetric = TRUE)
  values <- pmax(1e-6, pmin(0.25, eig$values))
  tcrossprod(sweep(eig$vectors, 2L, sqrt(values), "*"))
}

.hmamis_proposal_component <- function(index, state, center, bound, df,
                                       soft = FALSE) {
  center <- pmax(-0.875 * bound, pmin(0.875 * bound, center))
  latent <- bound * atanh(center / bound)
  jacobian <- 1 - (center / bound)^2
  covariance <- .hmamis_proposal_covariance(index, state)
  joint_scale <- ((df - 2) / df) * covariance /
    outer(jacobian[index], jacobian[index])
  upper <- chol(joint_scale)
  probability <- scalar_scale <- numeric(0)
  if (soft) {
    activity <- state$score^4
    phi <- activity + (1 - activity) * center^4 / (0.2^4 + center^4)
    upper <- sweep(upper, 2L, 0.25 + 0.75 * phi[index], "*")
    probability <- 0.001 + 0.949 * phi
    scalar_scale <- sqrt(0.01 * (df - 2) / df) / jacobian
  }
  list(index = index, location = latent[index], upper = upper,
       background = if (soft) setdiff(seq_along(center), index) else integer(0),
       scalar_location = latent, scalar_scale = scalar_scale,
       scalar_probability = probability)
}

.hmamis_proposal <- function(state, prior, scheme) {
  scheme <- match.arg(scheme, c("soft", "hard"))
  p <- length(state$center)
  bound <- prior$bound
  df <- 7
  stopifnot(
    p >= 1L, all(is.finite(state$center)),
    length(bound) == 1L, is.finite(bound), bound > 0
  )
  if (is.null(state$score)) state$score <- numeric(p)
  stopifnot(length(state$score) == p, all(is.finite(state$score)),
            all(state$score >= 0 & state$score <= 1))

  rank <- state$pilot_rank
  if (is.null(rank)) rank <- order(-abs(state$center), seq_len(p))
  stopifnot(length(rank) == p, setequal(rank, seq_len(p)))
  coverage <- sort(utils::head(rank, min(6L, p)))
  coverage_center <- state$center
  if (!is.null(state$draws) && !is.null(state$pilot_center)) {
    coverage_center <- state$pilot_center
  }
  stopifnot(length(coverage_center) == p, all(is.finite(coverage_center)))
  cover <- .hmamis_proposal_component(coverage, state, coverage_center, bound, df)
  active <- integer(0)
  if (identical(scheme, "hard")) {
    active <- sort(utils::head(order(-state$score, seq_len(p)), floor(0.05 * p)))
    adaptive <- if (length(active)) {
      .hmamis_proposal_component(active, state, state$center, bound, df)
    } else NULL
  } else {
    block <- sort(utils::head(rank, min(12L, p)))
    adaptive <- .hmamis_proposal_component(block, state, state$center, bound, df,
                                            soft = TRUE)
  }
  # Fold the hard parent into the defensive RHS component when J = 0.
  if (is.null(adaptive)) {
    components <- list(NULL, cover)
    probability <- c(0.525, 0.475)
  } else {
    components <- list(NULL, adaptive, cover)
    probability <- c(0.05, 0.475, 0.475)
  }
  list(scheme = scheme, p = p, bound = bound, df = df, active = active,
       coverage_block = coverage, activity = state$score,
       probability = probability, components = components)
}

.hmamis_proposal_draw <- function(proposal, N, prior) {
  stopifnot(length(N) == 1L, is.finite(N), N >= 1L, N == as.integer(N))
  p <- proposal$p
  bound <- proposal$bound
  df <- proposal$df
  category <- sample.int(length(proposal$components), N, replace = TRUE,
                         prob = proposal$probability)
  draws <- .hmamis_rhs_draw(p, N, prior)
  for (k in seq_along(proposal$components)) {
    component <- proposal$components[[k]]
    columns <- which(category == k)
    if (is.null(component) || !length(columns)) next
    index <- component$index
    z <- matrix(stats::rnorm(length(index) * length(columns)), length(index))
    z <- t(component$upper) %*% z
    radial <- sqrt(stats::rchisq(length(columns), df) / df)
    z <- sweep(sweep(z, 2L, radial, "/"), 1L, component$location, "+")
    draws[index, columns] <- .hmamis_proposal_box(z, bound)
    background <- component$background
    if (length(background)) {
      selected <- matrix(stats::runif(length(background) * length(columns)),
                         length(background))
      cells <- which(selected < component$scalar_probability[background],
                     arr.ind = TRUE)
      if (nrow(cells)) {
        rows <- background[cells[, 1L]]
        z <- component$scalar_location[rows] +
          component$scalar_scale[rows] * stats::rt(length(rows), df)
        draws[cbind(rows, columns[cells[, 2L]])] <- .hmamis_proposal_box(z, bound)
      }
    }
  }
  if (any(!is.finite(draws) | abs(draws) >= bound)) {
    stop("HMAMIS proposal produced a draw outside its numerical domain.", call. = FALSE)
  }
  draws
}

.hmamis_proposal_box <- function(z, bound) {
  theta <- bound * tanh(z / bound)
  inverse <- bound * atanh(theta / bound)
  if (any(!is.finite(inverse)) || any(abs(inverse - z) > 1e-8 * (1 + abs(z)))) {
    stop("HMAMIS proposal could not represent a bounded draw accurately.", call. = FALSE)
  }
  theta
}

.hmamis_proposal_log_add <- function(a, b) {
  top <- pmax(a, b)
  finite <- is.finite(top)
  top[finite] <- top[finite] + log1p(exp(-abs(a[finite] - b[finite])))
  top
}

.hmamis_proposal_log_ratio <- function(proposal, draws, log_prior) {
  stopifnot(
    is.matrix(draws), nrow(draws) == proposal$p,
    identical(dim(draws), dim(log_prior)),
    all(is.finite(draws)), all(abs(draws) < proposal$bound),
    !anyNA(log_prior), all(log_prior > -Inf)
  )
  scaled <- draws / proposal$bound
  latent <- proposal$bound * atanh(scaled)
  log_jacobian <- -log1p(-scaled) - log1p(scaled)
  df <- proposal$df
  mixture <- rep(-Inf, ncol(draws))
  for (k in seq_along(proposal$components)) {
    component <- proposal$components[[k]]
    ratio <- numeric(ncol(draws))
    if (!is.null(component)) {
      index <- component$index
      d <- length(index)
      z <- sweep(latent[index, , drop = FALSE], 1L, component$location, "-")
      log_scale <- sum(log(diag(component$upper)))
      z <- backsolve(component$upper, z, transpose = TRUE)
      ratio <- lgamma((df + d) / 2) - lgamma(df / 2) -
        d / 2 * log(df * pi) - log_scale -
        (df + d) / 2 * log1p(colSums(z^2) / df) +
        colSums(log_jacobian[index, , drop = FALSE] -
                  log_prior[index, , drop = FALSE])
      background <- component$background
      if (length(background)) {
        scale <- component$scalar_scale[background]
        probability <- component$scalar_probability[background]
        z <- sweep(latent[background, , drop = FALSE], 1L,
                   component$scalar_location[background], "-") / scale
        log_t <- stats::dt(z, df = df, log = TRUE) - log(scale) +
          log_jacobian[background, , drop = FALSE]
        log_background <- .hmamis_proposal_log_add(
          matrix(log1p(-probability), nrow = length(background), ncol = ncol(draws)),
          log(probability) + log_t - log_prior[background, , drop = FALSE]
        )
        ratio <- ratio + colSums(log_background)
      }
    }
    mixture <- .hmamis_proposal_log_add(mixture, log(proposal$probability[k]) + ratio)
  }
  mixture
}
