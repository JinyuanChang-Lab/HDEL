#' Numerical control for the high-dimensional over-identification test
#'
#' The test uses marginal empirical likelihood ratios and a Gaussian reference
#' distribution constructed from the covariance estimator in Chang et al.
#' (2021). These controls affect numerical computation only.
#'
#' @param simulations Number of Gaussian reference draws.
#' @param support_tolerance Threshold for the supports of theta and lambda.
#' @param rank_tolerance Relative eigenvalue threshold used by symmetric
#'   generalized inverses.
#' @param root_tolerance Tolerance for the scalar empirical-likelihood roots.
#' @param root_max_iterations Maximum scalar root iterations.
#' @param finite_difference_relative Relative step for the derivative of the
#'   sample mean estimating functions.
#' @param bias_correction Whether to apply the empirical-likelihood bias
#'   correction before calculating the test. The correction requires a fit with
#'   an L1 multiplier penalty.
#' @param store_reference Whether to retain the simulated reference statistics.
#' @param allow_legacy_fit Whether a converged legacy `OPTIM` fit without a
#'   full outer-stationarity diagnostic may be used.
#' @return A named control list.
#' @inherit overid_test references
#' @md
#' @export
overid_control <- function(simulations = 2000L,
                           support_tolerance = 1e-6,
                           rank_tolerance = sqrt(.Machine$double.eps),
                           root_tolerance = 1e-10,
                           root_max_iterations = 200L,
                           finite_difference_relative = 1e-5,
                           bias_correction = TRUE,
                           store_reference = FALSE,
                           allow_legacy_fit = FALSE) {
  positive <- function(value, name) {
    if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value <= 0) {
      stop("'", name, "' must be one positive finite number.", call. = FALSE)
    }
  }
  simulations <- .validate_count(simulations, "simulations")
  positive(support_tolerance, "support_tolerance")
  positive(rank_tolerance, "rank_tolerance")
  positive(root_tolerance, "root_tolerance")
  root_max_iterations <- .validate_count(root_max_iterations, "root_max_iterations")
  positive(finite_difference_relative, "finite_difference_relative")
  logical_names <- c("bias_correction", "store_reference", "allow_legacy_fit")
  logical_values <- list(bias_correction, store_reference, allow_legacy_fit)
  for (k in seq_along(logical_names)) {
    if (!is.logical(logical_values[[k]]) ||
        length(logical_values[[k]]) != 1L || is.na(logical_values[[k]])) {
      stop("'", logical_names[k], "' must be TRUE or FALSE.", call. = FALSE)
    }
  }
  list(
    simulations = as.integer(simulations),
    support_tolerance = support_tolerance,
    rank_tolerance = rank_tolerance,
    root_tolerance = root_tolerance,
    root_max_iterations = as.integer(root_max_iterations),
    finite_difference_relative = finite_difference_relative,
    bias_correction = bias_correction,
    store_reference = store_reference,
    allow_legacy_fit = allow_legacy_fit
  )
}

#' Result of a high-dimensional over-identification test
#'
#' @slot statistic Maximum marginal empirical likelihood ratio.
#' @slot contributions Componentwise marginal ratios indexed by `J`.
#' @slot critical_value Order-statistic cutoff matching the Monte Carlo
#'   p-value, or `Inf` when the simulation count cannot resolve the level.
#' @slot p_value Monte Carlo p-value.
#' @slot reject Logical rejection decision.
#' @slot alpha Significance level.
#' @slot J Tested moment indices.
#' @slot Rn Selected multiplier support.
#' @slot theta Parameter used to compute the marginal ratios.
#' @slot simulations Number of Gaussian reference draws.
#' @slot reference_distribution Stored reference statistics, when requested.
#' @slot status Numerical status.
#' @slot diagnostics Rank, root, solver, and simulation diagnostics.
#' @md
#' @exportClass ELoverid
setClass(
  "ELoverid",
  slots = list(
    statistic = "numeric",
    contributions = "numeric",
    critical_value = "numeric",
    p_value = "numeric",
    reject = "logical",
    alpha = "numeric",
    J = "integer",
    Rn = "integer",
    theta = "numeric",
    simulations = "integer",
    reference_distribution = "numeric",
    status = "character",
    diagnostics = "list"
  ),
  prototype = list(
    statistic = NA_real_,
    contributions = numeric(0),
    critical_value = NA_real_,
    p_value = NA_real_,
    reject = NA,
    alpha = 0.05,
    J = integer(0),
    Rn = integer(0),
    theta = numeric(0),
    simulations = 0L,
    reference_distribution = numeric(0),
    status = "not_assessed",
    diagnostics = list()
  )
)

setMethod("show", "ELoverid", function(object) {
  cat("High-Dimensional Empirical Likelihood Over-Identification Test\n",
      "-------------------------------------------------------------\n",
      sep = "")
  cat("status         :", object@status, "\n")
  cat("statistic      :", format(object@statistic), "\n")
  cat("critical value :", format(object@critical_value), "\n")
  cat("Monte Carlo p  :", format(object@p_value), "\n")
  cat("reject         :", format(object@reject), "\n")
  cat("|J| / |Rn|     :", length(object@J), "/", length(object@Rn), "\n")
  if (length(object@diagnostics$W_rank)) {
    cat("reference rank :", object@diagnostics$W_rank, "\n")
  }
  invisible(object)
})

.overid_symmetric_pinv <- function(matrix, tolerance) {
  matrix <- 0.5 * (matrix + t(matrix))
  eig <- eigen(matrix, symmetric = TRUE)
  scale <- max(abs(eig$values), 1)
  keep <- eig$values > tolerance * scale
  inverse <- matrix(0, nrow(matrix), ncol(matrix))
  if (any(keep)) {
    retained_vectors <- eig$vectors[, keep, drop = FALSE]
    inverse <- retained_vectors %*%
      diag(1 / eig$values[keep], nrow = sum(keep)) %*%
      t(retained_vectors)
  }
  list(
    inverse = inverse,
    rank = sum(keep),
    values = eig$values,
    threshold = tolerance * scale
  )
}

.overid_mean_gradient <- function(moment_fun, theta, support, relative_step) {
  base <- moment_fun(theta)
  gradient <- matrix(0, ncol(base), length(support))
  for (k in seq_along(support)) {
    coordinate <- support[k]
    step <- relative_step * (1 + abs(theta[coordinate]))
    plus <- minus <- theta
    plus[coordinate] <- plus[coordinate] + step
    minus[coordinate] <- minus[coordinate] - step
    plus_moments <- moment_fun(plus)
    minus_moments <- moment_fun(minus)
    if (!identical(dim(plus_moments), dim(base)) ||
        !identical(dim(minus_moments), dim(base)) ||
        any(!is.finite(plus_moments)) || any(!is.finite(minus_moments))) {
      stop("The moment function failed during over-identification differentiation.",
           call. = FALSE)
    }
    gradient[, k] <-
      (colMeans(plus_moments) - colMeans(minus_moments)) / (2 * step)
  }
  gradient
}

.overid_marginal_ratio <- function(values, control) {
  values <- as.numeric(values)
  if (all(values == 0)) {
    return(list(value = 0, lambda = 0, status = "all_zero", iterations = 0L))
  }
  positive <- values[values > 0]
  negative <- values[values < 0]
  if (!length(positive) || !length(negative)) {
    return(list(
      value = NA_real_, lambda = NA_real_, status = "no_two_sided_support",
      iterations = 0L
    ))
  }
  lower <- -1 / max(positive)
  upper <- -1 / min(negative)
  span <- upper - lower
  boundary <- max(sqrt(.Machine$double.eps) * span,
                  .Machine$double.eps * (1 + max(abs(c(lower, upper)))))
  interval <- c(lower + boundary, upper - boundary)
  score <- function(lambda) sum(values / (1 + lambda * values))
  root <- tryCatch(
    stats::uniroot(
      score, interval = interval, tol = control$root_tolerance,
      maxiter = control$root_max_iterations
    ),
    error = function(error) error
  )
  if (inherits(root, "error")) {
    return(list(
      value = NA_real_, lambda = NA_real_, status = "root_failure",
      iterations = control$root_max_iterations,
      message = conditionMessage(root)
    ))
  }
  predictor <- 1 + root$root * values
  if (any(!is.finite(predictor)) || any(predictor <= 0)) {
    return(list(
      value = NA_real_, lambda = root$root, status = "domain_failure",
      iterations = root$iter
    ))
  }
  value <- max(2 * sum(log(predictor)), 0)
  list(
    value = value, lambda = root$root, status = "converged",
    iterations = root$iter
  )
}

.overid_resolve_indices <- function(J, moments, Rn) {
  if (is.null(J)) return(as.integer(Rn))
  if (is.character(J)) {
    if (is.null(colnames(moments))) {
      stop("Character J requires moment-column names.", call. = FALSE)
    }
    J <- match(J, colnames(moments))
  }
  if (!length(J) || !.is_integer_value(J, upper = ncol(moments))) {
    stop("J must contain valid 1-based moment indices.", call. = FALSE)
  }
  if (anyDuplicated(J)) stop("J must not contain duplicates.", call. = FALSE)
  as.integer(J)
}

.validate_overid_seed <- function(seed) {
  if (!is.null(seed) &&
      (length(seed) != 1L || !.is_integer_value(seed, -.Machine$integer.max))) {
    stop("'seed' must be NULL or one integer.", call. = FALSE)
  }
}

.overid_with_seed <- function(seed, expression) {
  if (is.null(seed)) return(force(expression))
  .validate_overid_seed(seed)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  force(expression)
}

.overid_reference_plan <- function(solver_control, simulations, moments, rank) {
  setting <- .parallel_control(solver_control)
  requested <- setting$workers
  serial <- function(reason) {
    list(requested_workers = requested, planned_workers = 1L, used_workers = 1L,
         backend = "serial", reason = reason)
  }
  if (identical(requested, 1L)) return(serial("serial_requested"))
  if (isTRUE(getOption("HDEL.independent_worker"))) {
    return(serial("nested_workers_disabled"))
  }
  if (moments < 2L || moments > 2048L || rank > 2048L || simulations <= 512L) {
    return(serial("reference_workspace_or_shape"))
  }
  if (identical(requested, "auto") &&
      (simulations < 8192L || as.double(simulations) * moments * rank < 1e9)) {
    return(serial("small_gaussian_reference"))
  }
  if (!identical(getOption("matprod"), "default")) {
    return(serial("reference_matprod_unverified"))
  }
  if (!.mamis_reference_blas()) return(serial("blas_thread_safety_unverified"))
  hardware <- parallel::detectCores(logical = FALSE)
  if (!is.finite(hardware) || hardware < 2L) {
    return(serial("one_worker_available"))
  }
  blocks <- ceiling(simulations / 512)
  result <- .hdel_parallel_plan(setting, min(blocks, hardware), FALSE,
                                   "reference_workspace_or_shape")
  result$used_workers <- 1L
  result$backend <- "serial"
  result
}

.overid_reference_scores <- function(normals, transposed_factor, plan) {
  if (plan$planned_workers > 1L) {
    native <- tryCatch(
      overid_reference_rows_cpp(normals, transposed_factor, plan$planned_workers),
      error = function(condition) {
        list(reference = NULL, used_workers = 1L, reason = "reference_worker_failed")
      }
    )
    plan$reason <- native$reason
    if (!is.null(native$reference)) {
      plan$backend <- "openmp"
      plan$used_workers <- native$used_workers
      return(list(scores = native$reference, execution = plan))
    }
  }
  # Reuse the caller's Gaussian draws on fallback.
  gaussian <- normals %*% transposed_factor
  list(scores = apply(gaussian^2, 1L, max), execution = plan)
}

.overid_failure <- function(status, alpha, J, Rn, theta, control,
                            diagnostics, contributions = numeric(0)) {
  diagnostics$status <- status
  new(
    "ELoverid",
    statistic = if (length(contributions) && any(is.finite(contributions))) {
      max(contributions, na.rm = TRUE)
    } else NA_real_,
    contributions = contributions,
    critical_value = NA_real_,
    p_value = NA_real_,
    reject = NA,
    alpha = alpha,
    J = as.integer(J),
    Rn = as.integer(Rn),
    theta = theta,
    simulations = as.integer(control$simulations),
    reference_distribution = numeric(0),
    status = status,
    diagnostics = diagnostics
  )
}

.overid_mc_decision <- function(statistic, reference, alpha) {
  draws <- length(reference)
  denominator <- as.double(draws) + 1
  p_value <- (1 + sum(reference >= statistic)) / denominator

  # Check neighboring ranks so the cutoff matches the rounded p-value.
  rank <- min(draws, floor(alpha * denominator))
  if (rank > 0 && rank / denominator > alpha) {
    rank <- rank - 1
  } else if ((rank + 1) / denominator <= alpha) {
    rank <- rank + 1
  }
  index <- if (rank > 0) as.integer(denominator - rank) else NA_integer_
  critical <- if (is.na(index)) Inf else as.numeric(sort.int(reference, partial = index)[index])
  list(
    p_value = p_value, critical_value = critical, reject = p_value <= alpha,
    critical_value_index = index, p_resolution = 1 / denominator
  )
}

.overid_fitted_multiplier_penalty <- function(fit, problem) {
  info <- fit@diagnostics
  type <- info$fit_configuration$multiplier_penalty$type
  if (!is.null(type)) return(list(type = type, source = "fit_configuration"))
  # Older fitted objects may still record the penalty used by the backend.
  type <- info$multiplier_penalty %||% info$profile$stages$estimation$multiplier_penalty$type
  if (!is.null(type)) return(list(type = type, source = "legacy_fit_diagnostics"))
  list(type = problem@multiplier_penalty@type, source = "problem_unverified")
}

#' @details For recent fits the test uses the fitted multiplier tuning,
#'   including a \code{psolve()} override or a selected grid value. Reuse
#'   the fitted moment object and parameter order. Model checks follow
#'   \code{\link{infer}}, including \code{"legacy_anchor_only"} for older fits.
#'   Results without a fitted configuration use the supplied problem's tuning
#'   and are marked \code{"legacy_unverified"}.
#'
#'   The bias correction requires L1 on the fitted multiplier. An alternative
#'   penalty does not implicitly disable it; use
#'   \code{overid_control(bias_correction = FALSE)} for an uncorrected test.
#'
#'   With \eqn{B} Gaussian draws, the Monte Carlo p-value is one plus the
#'   count of reference statistics at least as large as the observed statistic,
#'   divided by \eqn{B+1}. Reject when the p-value is at most \code{alpha},
#'   equivalently when the statistic strictly exceeds the reported critical
#'   value. That value is \code{Inf} if \code{alpha} is below \eqn{1/(B+1)}.
#'
#'   For eligible larger simulations, the worker setting of \code{problem}
#'   can parallelize independent rows of the Gaussian reference matrix
#'   product. One worker or an ineligible runtime uses the original route.
#'   Draw order, quantiles, and the test statistic are unchanged.
#'   \code{diagnostics(result)$reference_parallel} records the execution.
#' @rdname overid_test
#' @export
setMethod(
  "overid_test",
  signature(object = "ELresult", problem = "ELproblem"),
  function(object, problem, J = NULL, alpha = 0.05,
           control = overid_control(), seed = NULL) {
    if (!is.list(control)) {
      stop("[overid_test] 'control' must be returned by overid_control().",
           call. = FALSE)
    }
    .assert_named_list(control, "control")
    control <- tryCatch(
      do.call(overid_control, control),
      error = function(error) {
        stop("[overid_test] Invalid control: ", conditionMessage(error),
             call. = FALSE)
      }
    )
    if (!isTRUE(object@converged)) {
      stop("[overid_test] The fitted object is not converged.", call. = FALSE)
    }
    if (!object@method %in% c("PG", "OPTIM")) {
      stop("[overid_test] Use a correctly specified optimization-based fit.",
           call. = FALSE)
    }
    if (object@method == "OPTIM" &&
        !isTRUE(control$allow_legacy_fit) &&
        !isTRUE(object@diagnostics$full_stationarity_assessed)) {
      stop(paste0(
        "[overid_test] Legacy OPTIM has no full stationarity certificate; ",
        "use PG or set control$allow_legacy_fit = TRUE explicitly."
      ), call. = FALSE)
    }
    if (!is.numeric(alpha) || length(alpha) != 1L ||
        !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
      stop("[overid_test] 'alpha' must lie in (0, 1).", call. = FALSE)
    }
    .validate_overid_seed(seed)
    if (!is.null(J)) {
      if (!length(J) ||
          !(is.character(J) && !anyNA(J) && all(nzchar(J)) ||
            .is_integer_value(J, upper = length(object@lambda)))) {
        stop("J must contain valid 1-based moment indices or column names.",
             call. = FALSE)
      }
      if (anyDuplicated(J)) stop("J must not contain duplicates.", call. = FALSE)
    }

    multiplier_penalty <- .overid_fitted_multiplier_penalty(object, problem)
    if (isTRUE(control$bias_correction) && !identical(multiplier_penalty$type, "L1")) {
      stop(paste0(
        "[overid_test] Bias correction requires an L1 multiplier penalty; ",
        "the multiplier penalty is ", multiplier_penalty$type, ". ",
        "Use an L1 fit, or request the uncorrected calculation explicitly ",
        "with overid_control(bias_correction = FALSE)."
      ), call. = FALSE)
    }
    binding <- .check_fit_configuration(object, problem, "overid_test")
    lambda_tuning <- binding$configuration$lambda_tuning %||% problem@tuning
    theta <- as.numeric(object@theta)
    lambda <- as.numeric(object@lambda)
    moment_fun <- .problem_moment_fun(problem)
    moments <- as.matrix(moment_fun(theta))
    if (!length(theta) || !length(lambda) || !nrow(moments) ||
        ncol(moments) != length(lambda) || any(!is.finite(moments))) {
      stop("[overid_test] Fit and moment dimensions are inconsistent.",
           call. = FALSE)
    }
    moment_names <- colnames(moments)
    default_J <- is.null(J)
    S <- which(abs(theta) > control$support_tolerance)
    Rn <- which(abs(lambda) > control$support_tolerance)
    J <- .overid_resolve_indices(J, moments, Rn)
    diagnostics <- list(
      contract_version = "1.2",
      method = "high_dimensional_empirical_likelihood_overid",
      status = "running",
      statistical_construction = "Chang_et_al_2021_equations_8_to_11",
      release_calibration = "pending",
      fit_binding = binding$status,
      lambda_tuning = lambda_tuning,
      multiplier_penalty = multiplier_penalty$type,
      multiplier_penalty_source = multiplier_penalty$source,
      default_J = default_J,
      test_index_rule = if (default_J) {
        "selected_multiplier_support"
      } else {
        "user_supplied"
      },
      support_theta = as.integer(S),
      Rn = as.integer(Rn),
      J = as.integer(J),
      J_equals_Rn = identical(sort(as.integer(J)), sort(as.integer(Rn))),
      tested_moment_count = length(J),
      selected_multiplier_count = length(Rn),
      tested_moment_fraction = length(J) / ncol(moments),
      selected_multiplier_fraction = length(Rn) / ncol(moments),
      n = nrow(moments), p = length(theta), r = ncol(moments),
      seed = seed,
      control = control
    )

    if (!length(Rn)) {
      return(.overid_failure(
        "empty_multiplier_support", alpha, J, Rn, theta, control, diagnostics
      ))
    }
    if (!length(J)) {
      return(.overid_failure(
        "empty_test_index", alpha, J, Rn, theta, control, diagnostics
      ))
    }

    gradient <- .overid_mean_gradient(
      moment_fun, theta, S, control$finite_difference_relative
    )
    theta_test <- theta
    if (isTRUE(control$bias_correction)) {
      predictor <- drop(1 + moments %*% lambda)
      if (any(!is.finite(predictor)) || any(predictor <= 0)) {
        return(.overid_failure(
          "bias_correction_domain_failure", alpha, J, Rn, theta,
          control, diagnostics
        ))
      }
      score_eta_R <- colMeans(
        moments[, Rn, drop = FALSE] / predictor
      )
      eta_R <- lambda_tuning * sign(lambda[Rn])
      diagnostics$bias_eta <- eta_R
      diagnostics$bias_score_eta <- score_eta_R
      diagnostics$bias_inner_kkt_discrepancy <- max(abs(
        score_eta_R - eta_R
      ))
      diagnostics$bias_inner_kkt_threshold <- max(
        control$root_tolerance, control$support_tolerance
      )
      diagnostics$bias_inner_kkt_passed <-
        diagnostics$bias_inner_kkt_discrepancy <=
        diagnostics$bias_inner_kkt_threshold
      if (length(S)) {
        V_R <- crossprod(moments[, Rn, drop = FALSE]) / nrow(moments)
        V_R_inverse <- .overid_symmetric_pinv(
          V_R, control$rank_tolerance
        )
        D_R <- gradient[Rn, , drop = FALSE]
        information <- crossprod(D_R, V_R_inverse$inverse %*% D_R)
        information_inverse <- .overid_symmetric_pinv(
          information, control$rank_tolerance
        )
        correction <- information_inverse$inverse %*%
          crossprod(D_R, V_R_inverse$inverse %*% eta_R)
        diagnostics$bias_covariance_rank <- V_R_inverse$rank
        diagnostics$bias_information_rank <- information_inverse$rank
        diagnostics$bias_correction <- drop(correction)
        if (V_R_inverse$rank < min(length(Rn), nrow(moments)) ||
            information_inverse$rank < length(S) ||
            any(!is.finite(correction))) {
          return(.overid_failure(
            "bias_correction_rank_failure", alpha, J, Rn, theta,
            control, diagnostics
          ))
        }
        theta_test[S] <- theta_test[S] - drop(correction)
      } else {
        diagnostics$bias_covariance_rank <- 0L
        diagnostics$bias_information_rank <- 0L
        diagnostics$bias_correction <- numeric(0)
      }
      names(theta_test) <- names(object@theta)
    } else {
      diagnostics$bias_correction <- rep(0, length(S))
    }

    test_moments <- as.matrix(moment_fun(theta_test))
    marginal <- lapply(
      J,
      function(j) .overid_marginal_ratio(test_moments[, j], control)
    )
    contributions <- vapply(marginal, `[[`, numeric(1), "value")
    names(contributions) <- if (!is.null(moment_names)) {
      moment_names[J]
    } else paste0("g", J)
    marginal_status <- vapply(marginal, `[[`, character(1), "status")
    diagnostics$marginal_status <- stats::setNames(marginal_status,
                                                    names(contributions))
    diagnostics$marginal_iterations <- stats::setNames(
      vapply(marginal, `[[`, integer(1), "iterations"),
      names(contributions)
    )
    if (any(!is.finite(contributions))) {
      return(.overid_failure(
        "marginal_el_failure", alpha, J, Rn, theta_test,
        control, diagnostics, contributions
      ))
    }

    A <- intersect(Rn, J)
    B_indices <- setdiff(Rn, J)
    C_indices <- setdiff(J, Rn)
    I <- c(A, B_indices, C_indices)
    J_order <- c(A, C_indices)
    R_order <- c(A, B_indices)
    test_gradient <- .overid_mean_gradient(
      moment_fun, theta_test, S, control$finite_difference_relative
    )
    D_J <- test_gradient[J_order, , drop = FALSE]
    D_R <- test_gradient[R_order, , drop = FALSE]
    V_R <- crossprod(test_moments[, R_order, drop = FALSE]) /
      nrow(test_moments)
    V_R_inverse <- .overid_symmetric_pinv(V_R, control$rank_tolerance)
    if (length(S)) {
      information <- crossprod(D_R, V_R_inverse$inverse %*% D_R)
      information_inverse <- .overid_symmetric_pinv(
        information, control$rank_tolerance
      )
      B_hat <- D_J %*% information_inverse$inverse %*%
        crossprod(D_R, V_R_inverse$inverse)
      information_rank <- information_inverse$rank
    } else {
      B_hat <- matrix(0, nrow = length(J_order), ncol = length(R_order))
      information_rank <- 0L
    }

    Q_hat <- matrix(0, length(J_order), length(I))
    Q_hat[cbind(seq_along(J_order), match(J_order, I))] <- 1
    Q_hat[, match(R_order, I)] <-
      Q_hat[, match(R_order, I), drop = FALSE] - B_hat
    V_I <- crossprod(test_moments[, I, drop = FALSE]) / nrow(test_moments)
    V_J_diagonal <- colMeans(test_moments[, J_order, drop = FALSE]^2)
    if (any(!is.finite(V_J_diagonal)) || any(V_J_diagonal <= 0)) {
      return(.overid_failure(
        "zero_marginal_variance", alpha, J, Rn, theta_test,
        control, diagnostics, contributions
      ))
    }
    standardizer <- diag(1 / sqrt(V_J_diagonal), length(J_order))
    W_hat <- standardizer %*% Q_hat %*% V_I %*%
      t(Q_hat) %*% standardizer
    W_hat <- 0.5 * (W_hat + t(W_hat))
    W_eigen <- eigen(W_hat, symmetric = TRUE)
    diagnostics$W_eigenvalues <- W_eigen$values
    W_scale <- max(abs(W_eigen$values), 1)
    if (min(W_eigen$values) < -control$rank_tolerance * W_scale) {
      return(.overid_failure(
        "reference_covariance_not_psd", alpha, J, Rn, theta_test,
        control, diagnostics, contributions
      ))
    }
    retained <- W_eigen$values > control$rank_tolerance * W_scale
    diagnostics$V_R_rank <- V_R_inverse$rank
    diagnostics$information_rank <- information_rank
    diagnostics$Q_rank <- qr(Q_hat, tol = control$rank_tolerance)$rank
    diagnostics$W_rank <- sum(retained)
    diagnostics$I <- as.integer(I)
    diagnostics$J_order <- as.integer(J_order)
    if (!any(retained)) {
      return(.overid_failure(
        "degenerate_reference_covariance", alpha, J, Rn, theta_test,
        control, diagnostics, contributions
      ))
    }

    square_root <- W_eigen$vectors[, retained, drop = FALSE] %*%
      diag(sqrt(W_eigen$values[retained]), sum(retained))
    reference_plan <- .overid_reference_plan(
      problem@control, control$simulations, nrow(square_root), ncol(square_root)
    )
    rng_kind <- RNGkind()
    rng_state_existed <- exists(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )
    rng_state_before <- if (rng_state_existed) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else integer(0)
    simulation <- .overid_with_seed(seed, {
      normals <- matrix(
        stats::rnorm(control$simulations * sum(retained)),
        nrow = control$simulations, ncol = sum(retained)
      )
      .overid_reference_scores(normals, t(square_root), reference_plan)
    })
    reference <- simulation$scores
    rng_state_after <- if (exists(
      ".Random.seed", envir = .GlobalEnv, inherits = FALSE
    )) {
      get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    } else integer(0)
    statistic <- max(contributions)
    decision <- .overid_mc_decision(statistic, reference, alpha)
    diagnostics$status <- "completed"
    bias_kkt_passed <- diagnostics$bias_inner_kkt_passed %||% TRUE
    diagnostics$quality <- if (isTRUE(bias_kkt_passed)) {
      "numerically-completed"
    } else {
      "numerical-warning"
    }
    diagnostics$quality_reason <- if (isTRUE(bias_kkt_passed)) {
      "The test statistic and Gaussian reference simulation completed."
    } else {
      paste(
        "The test statistic and Gaussian reference simulation completed,",
        "but the bias-correction multiplier failed its independent KKT check."
      )
    }
    diagnostics$critical_value_rule <- "plus_one_monte_carlo"
    diagnostics$critical_value_index <- decision$critical_value_index
    diagnostics$reference_parallel <- simulation$execution
    diagnostics$reference_min <- min(reference)
    diagnostics$reference_max <- max(reference)
    diagnostics$monte_carlo_p_resolution <- decision$p_resolution
    diagnostics$rng <- list(
      rng_kind = unname(rng_kind),
      seed_supplied = !is.null(seed),
      seed = if (is.null(seed)) NA_integer_ else as.integer(seed),
      caller_state_existed = rng_state_existed,
      caller_state_restored = if (is.null(seed)) NA else
        identical(rng_state_before, rng_state_after),
      state_before = rng_state_before,
      state_after = rng_state_after
    )

    new(
      "ELoverid",
      statistic = statistic,
      contributions = contributions,
      critical_value = decision$critical_value,
      p_value = decision$p_value,
      reject = decision$reject,
      alpha = alpha,
      J = as.integer(J),
      Rn = as.integer(Rn),
      theta = theta_test,
      simulations = as.integer(control$simulations),
      reference_distribution = if (control$store_reference) {
        reference
      } else numeric(0),
      status = "completed",
      diagnostics = diagnostics
    )
  }
)

#' @rdname result-diagnostics
#' @export
setMethod("fit_status", "ELoverid", function(object) object@status)

#' @rdname result-diagnostics
#' @export
setMethod("diagnostics", "ELoverid", function(object) object@diagnostics)

#' @rdname result-diagnostics
#' @export
setMethod("diagnose", "ELoverid", function(object, ...) {
  completed <- identical(object@status, "completed")
  bias_kkt_passed <- object@diagnostics$bias_inner_kkt_passed %||% TRUE
  .make_diagnostic_summary(
    type = "over-identification test",
    method = "overid_test",
    status = object@status,
    converged = completed,
    diagnostics = object@diagnostics,
    extra_work = c(
      "tested moments" = length(object@J),
      "selected multiplier moments" = length(object@Rn),
      "Gaussian simulations" = object@simulations
    ),
    usable = completed && isTRUE(bias_kkt_passed)
  )
})

#' Summarize an HDEL over-identification test
#'
#' @param object An ELoverid object.
#' @param ... Unused.
#' @return A summary.HDELoverid object containing the test decision,
#'   componentwise contributions, selected sets, ranks, and Monte Carlo
#'   diagnostics.
#' @md
#' @export
setMethod("summary", "ELoverid", function(object, ...) {
  contribution_names <- names(object@contributions)
  if (is.null(contribution_names)) {
    contribution_names <- paste0("g", object@J)
  }
  contributions <- data.frame(
    moment = contribution_names,
    index = object@J,
    statistic = as.numeric(object@contributions),
    stringsAsFactors = FALSE
  )
  if (nrow(contributions)) {
    contributions <- contributions[
      order(contributions$statistic, decreasing = TRUE, na.last = TRUE),
      , drop = FALSE
    ]
    rownames(contributions) <- NULL
  }
  structure(
    list(
      test = data.frame(
        statistic = object@statistic,
        critical_value = object@critical_value,
        p_value = object@p_value,
        alpha = object@alpha,
        reject = object@reject,
        stringsAsFactors = FALSE
      ),
      contributions = contributions,
      J = object@J,
      Rn = object@Rn,
      test_index_rule = object@diagnostics$test_index_rule %||%
        "not_recorded",
      ranks = c(
        V_R = object@diagnostics$V_R_rank %||% NA_integer_,
        information = object@diagnostics$information_rank %||% NA_integer_,
        Q = object@diagnostics$Q_rank %||% NA_integer_,
        reference = object@diagnostics$W_rank %||% NA_integer_
      ),
      simulations = object@simulations,
      status = object@status,
      diagnostics = diagnose(object)
    ),
    class = "summary.HDELoverid"
  )
})

#' @export
print.summary.HDELoverid <- function(x, ..., max_contributions = 10L) {
  if (!is.numeric(max_contributions) || length(max_contributions) != 1L ||
      is.na(max_contributions) || max_contributions < 1L) {
    stop("'max_contributions' must be one positive integer.", call. = FALSE)
  }
  cat("HDEL Over-Identification Test\n",
      "------------------------------\n", sep = "")
  cat("status              :", x$status, "\n")
  cat("statistic           :", format(x$test$statistic), "\n")
  cat("critical value      :", format(x$test$critical_value), "\n")
  cat("Monte Carlo p-value :", format(x$test$p_value), "\n")
  cat("reject              :", format(x$test$reject), "\n")
  cat("tested / selected   :", length(x$J), "/", length(x$Rn), "\n")
  cat("test-index rule     :", x$test_index_rule, "\n")
  cat("Gaussian draws      :", x$simulations, "\n")
  cat("effective ranks     :\n")
  print(data.frame(component = names(x$ranks), rank = unname(x$ranks)),
        row.names = FALSE)
  if (nrow(x$contributions)) {
    shown <- utils::head(x$contributions, as.integer(max_contributions))
    cat("\nLargest marginal contributions", if (nrow(shown) <
        nrow(x$contributions)) paste0(" (first ", nrow(shown), ")") else "",
        ":\n", sep = "")
    print(shown, row.names = FALSE)
  }
  invisible(x)
}

#' Plot an HDEL over-identification test
#'
#' @param x An ELoverid object.
#' @param type Either componentwise marginal contributions or the stored
#'   Gaussian reference distribution.
#' @param main Optional plot title.
#' @param ... Additional graphical arguments.
#' @return Invisibly, the plotted values.
#' @md
#' @export
plot.ELoverid <- function(x,
                          type = c("contributions", "reference"),
                          main = NULL, ...) {
  type <- match.arg(type)
  if (identical(type, "contributions")) {
    values <- x@contributions
    if (!length(values) || any(!is.finite(values))) {
      stop("Finite marginal contributions are required for plotting.",
           call. = FALSE)
    }
    labels <- names(values)
    if (is.null(labels)) labels <- paste0("g", x@J)
    order_index <- order(values)
    graphics::barplot(
      values[order_index], names.arg = labels[order_index], horiz = TRUE,
      xlab = "Marginal empirical likelihood ratio",
      main = if (is.null(main)) "Over-identification contributions" else main,
      ...
    )
    if (is.finite(x@critical_value)) {
      graphics::abline(v = x@critical_value, lty = 2L)
    }
    return(invisible(data.frame(
      moment = labels, statistic = as.numeric(values),
      stringsAsFactors = FALSE
    )))
  }
  reference <- x@reference_distribution
  if (!length(reference)) {
    stop(paste(
      "The Gaussian reference distribution was not stored; rerun with",
      "overid_control(store_reference = TRUE)."
    ), call. = FALSE)
  }
  if (any(!is.finite(reference))) {
    stop("The stored Gaussian reference distribution is not finite.",
         call. = FALSE)
  }
  graphics::hist(
    reference, xlab = "Maximum squared Gaussian coordinate",
    main = if (is.null(main)) "Gaussian reference distribution" else main,
    ...
  )
  if (is.finite(x@statistic)) graphics::abline(v = x@statistic, lty = 1L)
  if (is.finite(x@critical_value)) {
    graphics::abline(v = x@critical_value, lty = 2L)
  }
  invisible(reference)
}
