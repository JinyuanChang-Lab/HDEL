#' Statistical tuning grid
#'
#' For `PG` and `OPTIM`, supply `tau` and `tuning` as vectors of candidate
#' values for the same arguments in [psolve()]. Each pair is fitted by [tune()].
#' Use [tuning_plan()] to inspect the combinations before fitting.
#'
#' For an explicit [Misspecification()] model, use `xi_tuning` and
#' `lambda_tuning` for the auxiliary and multiplier penalties. Rules `"A"`
#' and `"B"` reproduce the finite-sample coefficient constructions used for the
#' two-stage unknown-moment-validity estimator. They preserve the same
#' theoretical rates and differ only in the finite-sample coefficient rule.
#' For a known-valid subset, `tuning_plan()` uses the adaptive-stage SCAD
#' order to construct a single candidate grid by convention.
#'
#' The `xi_range` and `lambda_range` arguments give ranges of coefficients
#' that multiply the method-specific theoretical rates. [tuning_values()]
#' resolves them after `n`, `r`, and the statistical stage are known.
#'
#' @param rule One of `"B"`, `"A"`, or `"custom"`. If omitted, supplying
#'   absolute values selects `"custom"`. With no values, `TuningGrid()`
#'   selects rule `"B"` for explicit misspecification models.
#' @param xi_range,lambda_range Positive length-two coefficient ranges. Defaults
#'   depend on `rule`.
#' @param npoints For rules A and B, one integer for both axes or two
#'   integers giving the number of points on each axis. A custom grid
#'   uses the distinct candidate values supplied for each axis.
#' @param tau,tuning Non-negative candidate values for the parameter and
#'   multiplier penalties in PG and OPTIM. Supply both grid axes, using only
#'   one name per axis.
#' @param xi_tuning,lambda_tuning Absolute non-negative values for
#'   `rule = "custom"`. Each may be a numeric vector, reused for every stage,
#'   or a named list with components `single`, `initial`, and/or `adaptive`.
#'   Existing PG and OPTIM calls can still use these names for `tau` and
#'   `tuning`, respectively.
#' @param pi_range,nu_range,pi,nu Compatibility aliases for `xi_range`,
#'   `lambda_range`, `xi_tuning`, and `lambda_tuning`, respectively.
#' @return An `ELTuningGrid` object.
#' @examples
#' X <- cbind(1 + seq(-1, 1, length.out = 21), rep(c(-1, 0, 1), 7))
#' problem <- ELproblem(Moment(model = "mean", x = list(X = X)),
#'                      parameter_dim = 2, method = "PG")
#' grid <- TuningGrid(tau = c(0.02, 0.05), tuning = c(0.05, 0.1))
#' tuning_plan(problem, grid)$single[c("tau", "tuning")]
#' selection <- tune(problem, grid)
#' selected_fit(selection)
#' @md
#' @export
TuningGrid <- function(rule = c("B", "A", "custom"),
                       xi_range = NULL, lambda_range = NULL,
                       npoints = 10L,
                       xi_tuning = NULL, lambda_tuning = NULL,
                       pi_range = NULL, nu_range = NULL,
                       pi = NULL, nu = NULL,
                       tau = NULL, tuning = NULL) {
  xi_range <- .resolve_tuning_alias(xi_range = xi_range, pi_range = pi_range)
  lambda_range <- .resolve_tuning_alias(lambda_range = lambda_range, nu_range = nu_range)
  xi_tuning <- .resolve_tuning_alias(xi_tuning = xi_tuning, pi = pi, tau = tau)
  lambda_tuning <- .resolve_tuning_alias(lambda_tuning = lambda_tuning, nu = nu, tuning = tuning)
  absolute <- !is.null(xi_tuning) || !is.null(lambda_tuning)
  if (missing(rule) && absolute) rule <- "custom"
  rule <- match.arg(rule)
  npoints <- .validate_grid_npoints(npoints)

  if (identical(rule, "custom")) {
    if (!is.null(xi_range) || !is.null(lambda_range)) {
      stop("'xi_range' and 'lambda_range' are not used by a custom grid.",
           call. = FALSE)
    }
    if (is.null(xi_tuning) || is.null(lambda_tuning)) {
      stop("A custom grid requires both 'tau' and 'tuning' ",
           "(or 'xi_tuning' and 'lambda_tuning').", call. = FALSE)
    }
    values <- list(
      pi = .normalize_tuning_values(xi_tuning, if (is.null(tau)) "xi_tuning" else "tau"),
      nu = .normalize_tuning_values(
        lambda_tuning, if (is.null(tuning)) "lambda_tuning" else "tuning"
      )
    )
    pi_range <- numeric(0)
    nu_range <- numeric(0)
  } else {
    if (absolute) {
      stop("Absolute tuning values require rule = 'custom'.",
           call. = FALSE)
    }
    if (is.null(xi_range)) {
      xi_range <- if (identical(rule, "B")) c(0.02, 0.20) else c(0.025, 0.25)
    }
    if (is.null(lambda_range)) lambda_range <- c(0.02, 0.20)
    pi_range <- .validate_tuning_range(xi_range, "xi_range")
    nu_range <- .validate_tuning_range(lambda_range, "lambda_range")
    values <- list()
  }

  new(
    "ELTuningGrid",
    rule = rule,
    pi_range = pi_range,
    nu_range = nu_range,
    npoints = npoints,
    values = values
  )
}

#' @rdname TuningGrid
#' @aliases ELTuningGrid-class
#' @exportClass ELTuningGrid
setClass(
  "ELTuningGrid",
  slots = list(
    rule = "character",
    pi_range = "numeric",
    nu_range = "numeric",
    npoints = "integer",
    values = "list"
  ),
  prototype = list(
    rule = "B",
    pi_range = c(0.02, 0.20),
    nu_range = c(0.02, 0.20),
    npoints = c(10L, 10L),
    values = list()
  )
)

setValidity("ELTuningGrid", function(object) {
  if (length(object@rule) != 1L ||
      !object@rule %in% c("A", "B", "custom")) {
    return("The tuning-grid rule is not supported.")
  }
  if (length(object@npoints) != 2L || anyNA(object@npoints) ||
      any(object@npoints < 1L)) {
    return("npoints must contain two positive integers.")
  }
  if (identical(object@rule, "custom")) {
    if (length(object@pi_range) || length(object@nu_range) ||
        !all(c("pi", "nu") %in% names(object@values))) {
      return("A custom grid must contain absolute pi and nu values only.")
    }
  } else {
    valid_range <- function(x) {
      length(x) == 2L && all(is.finite(x)) && x[1L] > 0 && x[2L] >= x[1L]
    }
    if (!valid_range(object@pi_range) || !valid_range(object@nu_range) ||
        length(object@values)) {
      return("A rate-based grid must contain valid coefficient ranges only.")
    }
  }
  TRUE
})

setMethod("show", "ELTuningGrid", function(object) {
  cat("HDEL Tuning Grid\n",
      "-----------------\n", sep = "")
  cat("rule       :", object@rule, "\n")
  if (identical(object@rule, "custom")) {
    stages <- intersect(names(object@values$pi), names(object@values$nu))
    sizes <- paste(lengths(object@values$pi[stages]), "x",
                   lengths(object@values$nu[stages]))
    if (length(unique(sizes)) == 1L) {
      cat("grid points:", sizes[1L], "\n")
    } else {
      for (j in seq_along(stages)) cat(stages[j], "grid points:", sizes[j], "\n")
    }
  } else {
    cat("grid points:", paste(object@npoints, collapse = " x "), "\n")
    cat("xi-tuning coefficients:",
        paste(format(object@pi_range), collapse = " to "), "\n")
    cat("lambda-tuning coefficients:",
        paste(format(object@nu_range), collapse = " to "), "\n")
  }
  invisible(object)
})

.validate_grid_npoints <- function(value) {
  if (!length(value) || length(value) > 2L || !.is_integer_value(value)) {
    stop("'npoints' must contain one or two positive integers.", call. = FALSE)
  }
  value <- rep(value, length.out = 2L)
  if (prod(value) > .Machine$integer.max) {
    stop("'npoints' would produce too many tuning candidates.", call. = FALSE)
  }
  as.integer(value)
}

.resolve_tuning_alias <- function(...) {
  supplied <- Filter(Negate(is.null), list(...))
  if (length(supplied) > 1L) {
    stop("Supply only one of ", paste(sprintf("'%s'", names(supplied)), collapse = ", "),
         " for the same grid axis.", call. = FALSE)
  }
  if (length(supplied)) supplied[[1L]] else NULL
}

.validate_tuning_range <- function(value, name) {
  if (!is.numeric(value) || length(value) != 2L || anyNA(value) ||
      any(!is.finite(value)) || value[1L] <= 0 || value[2L] < value[1L]) {
    stop("'", name, "' must satisfy 0 < lower <= upper.", call. = FALSE)
  }
  as.numeric(value)
}

.normalize_tuning_values <- function(value, name) {
  validate <- function(x, label) {
    if (!is.numeric(x) || !length(x) || anyNA(x) ||
        any(!is.finite(x)) || any(x < 0)) {
      stop("Custom ", label, " values must be finite and non-negative.",
           call. = FALSE)
    }
    sort(unique(as.numeric(x)))
  }
  if (is.numeric(value)) {
    resolved <- validate(value, name)
    return(list(single = resolved, initial = resolved, adaptive = resolved))
  }
  if (!is.list(value) || !length(value) || is.null(names(value)) ||
      any(!nzchar(names(value))) ||
      any(!names(value) %in% c("single", "initial", "adaptive"))) {
    stop("Custom '", name, "' must be numeric or a stage-named list.",
         call. = FALSE)
  }
  stats::setNames(
    lapply(
      seq_along(value),
      function(j) validate(value[[j]], paste0(name, "$", names(value)[j]))
    ),
    names(value)
  )
}

.geometric_tuning_sequence <- function(range, length.out) {
  if (length.out == 1L) return(range[1L])
  exp(seq(log(range[1L]), log(range[2L]), length.out = length.out))
}

#' Resolve a statistical tuning grid
#'
#' @param object An `ELTuningGrid` object.
#' @param n Sample size.
#' @param r Number of moment conditions.
#' @param stage One of `"single"`, `"initial"`, or `"adaptive"`.
#' @return A data frame containing every `xi_tuning`-by-`lambda_tuning`
#'   combination and the rate metadata used to create it. The `pi` and `nu`
#'   columns are retained as compatibility aliases during the transition.
#' @export
tuning_values <- function(object, n, r,
                          stage = c("single", "initial", "adaptive")) {
  if (!is(object, "ELTuningGrid")) {
    stop("'object' must be an ELTuningGrid.", call. = FALSE)
  }
  stage <- match.arg(stage)
  if (length(n) != 1L || !.is_integer_value(n) ||
      length(r) != 1L || !.is_integer_value(r, lower = 2L)) {
    stop("'n' and 'r' must be positive integers, with r at least two.",
         call. = FALSE)
  }

  if (identical(object@rule, "custom")) {
    pi_values <- object@values$pi[[stage]]
    nu_values <- object@values$nu[[stage]]
    if (is.null(pi_values) || is.null(nu_values)) {
      stop("The custom grid does not define both pi and nu for stage '",
           stage, "'.", call. = FALSE)
    }
    pi_coefficients <- rep(NA_real_, length(pi_values))
    nu_coefficients <- rep(NA_real_, length(nu_values))
    pi_rate <- nu_rate <- NA_real_
    pi_exponent <- nu_exponent <- NA_real_
    pi_factor <- nu_factor <- NA_real_
  } else {
    if (identical(stage, "single")) {
      stop("Rules A and B are defined only for the initial and adaptive ",
           "unknown-validity stages.", call. = FALSE)
    }
    ratio <- n / r
    pi_base <- .geometric_tuning_sequence(object@pi_range, object@npoints[1L])
    nu_base <- .geometric_tuning_sequence(object@nu_range, object@npoints[2L])
    pi_factor <- if (identical(object@rule, "B")) {
      min(4, max(1, ratio^2))
    } else {
      min(3, max(1, ratio^(log(3) / log(2))))
    }
    nu_factor <- min(2, max(1.25, ratio))
    pi_rate <- log(r) / n
    nu_rate <- log(as.double(r) * n) / n
    pi_exponent <- if (identical(stage, "initial")) 0.6 else 0.4
    nu_exponent <- 0.4
    pi_coefficients <- pi_base * pi_factor
    nu_coefficients <- nu_base * nu_factor
    pi_values <- pi_coefficients * pi_rate^pi_exponent
    nu_values <- nu_coefficients * nu_rate^nu_exponent
  }

  out <- expand.grid(
    pi_index = seq_along(pi_values),
    nu_index = seq_along(nu_values),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  out$pi <- pi_values[out$pi_index]
  out$nu <- nu_values[out$nu_index]
  out$xi_tuning <- out$pi
  out$lambda_tuning <- out$nu
  out$pi_coefficient <- pi_coefficients[out$pi_index]
  out$nu_coefficient <- nu_coefficients[out$nu_index]
  out$stage <- stage
  out$rule <- object@rule
  out$pi_rate <- pi_rate
  out$nu_rate <- nu_rate
  out$pi_exponent <- pi_exponent
  out$nu_exponent <- nu_exponent
  out$pi_factor <- pi_factor
  out$nu_factor <- nu_factor
  out$tuning_index <- seq_len(nrow(out))
  out
}

#' Construct the tuning plan for a problem
#'
#' This function resolves the grid but does not fit the model. Unknown moment
#' validity produces initial and adaptive plans. The known-valid-subset profile
#' produces one single-stage plan; a rate-based grid uses the adaptive SCAD
#' order as an explicit package convention, while a custom grid uses the
#' supplied absolute values. For PG and OPTIM, supply a custom grid with
#' \code{TuningGrid(tau = ..., tuning = ...)}. The single-stage plan and
#' candidate table use the same \code{tau} and \code{tuning} names as
#' \code{\link{psolve}}.
#'
#' @param problem An `ELproblem`.
#' @param grid An `ELTuningGrid`.
#' @return A named list of tuning data frames.
#' @export
tuning_plan <- function(problem, grid = TuningGrid()) {
  .tuning_plan_details(problem, grid)$plan
}

.check_tuning_grid <- function(problem, grid) {
  if (!is(grid, "ELTuningGrid")) {
    stop("'grid' must be an ELTuningGrid.", call. = FALSE)
  }
  if (is.null(problem@misspecification) && !identical(grid@rule, "custom")) {
    stop("Rules A and B require an explicit misspecification model. For ",
         problem@method, ", supply a custom grid such as ",
         "TuningGrid(tau = c(0.02, 0.05), tuning = c(0.05, 0.1)).",
         call. = FALSE)
  }
}

.tuning_plan_details <- function(problem, grid) {
  if (!is(problem, "ELproblem")) {
    stop("'problem' must be an ELproblem.", call. = FALSE)
  }
  if (identical(problem@method, "HMAMIS")) {
    stop("HMAMIS requires a fixed multiplier tuning value supplied to psolve().",
         call. = FALSE)
  }
  .check_tuning_grid(problem, grid)
  evaluated <- .problem_moment_fun(problem)(problem@theta0)
  if (!is.matrix(evaluated) || !nrow(evaluated) || !ncol(evaluated) ||
      any(!is.finite(evaluated))) {
    stop("The moment function must return a finite, non-empty matrix at theta0.",
         call. = FALSE)
  }
  n <- nrow(evaluated)
  r <- ncol(evaluated)
  unknown <- !is.null(problem@misspecification) &&
    identical(problem@misspecification@model, "unknown_moment_validity")
  known <- !is.null(problem@misspecification) &&
    identical(problem@misspecification@model, "known_valid_moments")
  if (unknown) {
    plan <- list(
      initial = tuning_values(grid, n, r, "initial"),
      adaptive = tuning_values(grid, n, r, "adaptive")
    )
  } else if (known && !identical(grid@rule, "custom")) {
    single <- tuning_values(grid, n, r, "adaptive")
    single$rate_stage <- single$stage
    single$stage <- "single"
    plan <- list(single = single)
  } else {
    single <- tuning_values(grid, n, r, "single")
    if (is.null(problem@misspecification)) {
      single$tau <- single$pi
      single$tuning <- single$nu
    }
    plan <- list(single = single)
  }
  list(plan = plan, n = n, r = r)
}

#' Tuning-selection result
#'
#' Stores the complete candidate table, all fitted objects, the selected
#' strict-certified, balanced-approximate, or finite fit, and metadata
#' describing ties, boundary selection, and the unfiltered criterion minimum.
#'
#' @param object An `ELTuningResult` object.
#' @param ... Additional arguments passed to the coefficient method for the
#'   selected fit.
#'
#' @slot candidates Candidate-level tuning, BIC, support, status, and
#'   numerical-quality information.
#' @slot fits All fitted candidate objects, including `NULL` for failed fits.
#' @slot selected Integer index of the selected candidate, or `integer(0)`.
#' @slot selected_fit Selected empirical-likelihood result, or `NULL`.
#' @slot criterion Name of the selection criterion.
#' @slot eligibility Candidate eligibility rule.
#' @slot metadata Grid, tie, boundary, and unfiltered-selection metadata.
#' @exportClass ELTuningResult
setClass(
  "ELTuningResult",
  slots = list(
    candidates = "data.frame",
    fits = "list",
    selected = "integer",
    selected_fit = "ANY",
    criterion = "character",
    eligibility = "character",
    metadata = "list"
  ),
  prototype = list(
    candidates = data.frame(),
    fits = list(),
    selected = integer(0),
    selected_fit = NULL,
    criterion = "BIC",
    eligibility = "certified",
    metadata = list()
  )
)

setMethod("show", "ELTuningResult", function(object) {
  cat("HDEL Tuning Selection\n",
      "----------------------\n", sep = "")
  cat("criterion  :", object@criterion, "\n")
  cat("eligibility:", object@eligibility, "\n")
  cat("candidates :", nrow(object@candidates), "\n")
  if (length(object@selected)) {
    row <- object@candidates[object@selected, , drop = FALSE]
    labels <- if ("tau" %in% names(row)) {
      c("tau", "tuning")
    } else {
      c("xi_tuning", "lambda_tuning")
    }
    cat(sprintf("selected   : %d (%s = %s, %s = %s)\n", object@selected,
                labels[1L], format(row$xi_tuning %||% row$pi),
                labels[2L], format(row$lambda_tuning %||% row$nu)))
  } else {
    cat("selected   : none\n")
  }
  invisible(object)
})

#' @rdname selected_fit
#' @aliases selected_fit,ELTuningResult-method
#' @export
setMethod("selected_fit", "ELTuningResult", function(object) {
  object@selected_fit
})

#' @rdname ELTuningResult-class
#' @aliases coef,ELTuningResult-method
setMethod("coef", "ELTuningResult", function(object, ...) {
  fit <- selected_fit(object)
  if (is.null(fit)) {
    stop("No tuning candidate satisfies the requested eligibility rule.",
         call. = FALSE)
  }
  coef(fit, ...)
})

#' @rdname ELTuningResult-class
#' @aliases diagnostics,ELTuningResult-method
setMethod("diagnostics", "ELTuningResult", function(object) {
  list(candidates = object@candidates, metadata = object@metadata)
})

.tuning_bic <- function(fit, problem, support_tolerance) {
  theta <- coef(fit)
  moments <- .problem_moment_fun(problem)(theta)
  if (!is.matrix(moments) || !nrow(moments) || !ncol(moments) ||
      any(!is.finite(moments))) {
    return(list(value = Inf, df_parameter = NA_integer_,
                df_multiplier = NA_integer_))
  }
  xi <- if (is(fit, "ELresultMISSPEC")) fit@xi else numeric(0)
  if (length(xi)) {
    if (length(xi) != ncol(moments) || any(!is.finite(xi))) {
      return(list(value = Inf, df_parameter = NA_integer_,
                  df_multiplier = NA_integer_))
    }
    moments <- sweep(moments, 2L, xi, "-")
  }
  score <- sum(colMeans(moments)^2) / ncol(moments)
  score <- max(score, .Machine$double.xmin)
  parameter <- c(theta, xi)
  df_parameter <- sum(abs(parameter) > support_tolerance)
  df_multiplier <- sum(abs(fit@lambda) > support_tolerance)
  value <- log(score) +
    (df_parameter + df_multiplier) * log(nrow(moments)) / nrow(moments)
  list(value = if (is.finite(value)) value else Inf,
       df_parameter = df_parameter,
       df_multiplier = df_multiplier)
}

.known_validity_bic <- function(fit, problem, support_tolerance) {
  empty <- function(domain_valid = FALSE) {
    list(
      value = Inf,
      empirical_likelihood_ratio = Inf,
      df_parameter = NA_integer_,
      df_multiplier = NA_integer_,
      df_criterion = NA_integer_,
      domain_valid = domain_valid,
      numerically_admissible = FALSE
    )
  }
  if (!is(fit, "ELresultMISSPEC")) return(empty())

  diagnostics <- fit@diagnostics
  domain_valid <- !identical(diagnostics$inner_domain_valid, FALSE)
  if (isTRUE(diagnostics$inner_unbounded) ||
      isTRUE(diagnostics$inner_work_limit_reached) ||
      !isTRUE(diagnostics$inner_solver_converged) ||
      !isTRUE(diagnostics$inner_kkt_passed) ||
      !domain_valid) {
    return(empty(domain_valid))
  }

  theta <- as.numeric(fit@theta)
  xi <- as.numeric(fit@xi)
  lambda <- as.numeric(fit@lambda)
  moments <- tryCatch(
    .known_validity_moment_matrix(problem, theta),
    error = function(condition) NULL
  )
  if (is.null(moments) || any(!is.finite(c(theta, xi, lambda)))) {
    return(empty())
  }
  r <- ncol(moments)
  xi_index <- as.integer(fit@xi_index)
  if (length(lambda) != r || length(xi) != length(xi_index) ||
      anyNA(xi_index) || any(xi_index < 1L | xi_index > r) ||
      anyDuplicated(xi_index)) {
    return(empty())
  }

  adjusted <- moments
  if (length(xi_index)) {
    adjusted[, xi_index] <- sweep(
      moments[, xi_index, drop = FALSE], 2L, xi, "-"
    )
  }
  predictor <- 1 + drop(adjusted %*% lambda)
  if (any(!is.finite(predictor)) || any(predictor <= 0)) {
    return(empty())
  }

  empirical_likelihood_ratio <- 2 * sum(log(predictor))
  df_parameter <- sum(abs(c(theta, xi)) > support_tolerance)
  df_multiplier <- sum(abs(lambda) > support_tolerance)
  value <- empirical_likelihood_ratio +
    log(nrow(adjusted)) * df_parameter
  list(
    value = if (is.finite(value)) value else Inf,
    empirical_likelihood_ratio = empirical_likelihood_ratio,
    df_parameter = as.integer(df_parameter),
    df_multiplier = as.integer(df_multiplier),
    df_criterion = as.integer(df_parameter),
    domain_valid = TRUE,
    numerically_admissible = TRUE
  )
}

.unknown_stage_bic <- function(stage, problem, support_tolerance) {
  if (!is.list(stage) || is.null(stage$theta) || is.null(stage$lambda)) {
    return(list(value = Inf, df_parameter = NA_integer_,
                df_multiplier = NA_integer_))
  }
  p <- length(problem@theta0)
  parameter <- as.numeric(stage$theta)
  if (length(parameter) <= p || any(!is.finite(parameter))) {
    return(list(value = Inf, df_parameter = NA_integer_,
                df_multiplier = NA_integer_))
  }
  theta <- parameter[seq_len(p)]
  xi <- parameter[p + seq_len(length(parameter) - p)]
  moments <- tryCatch(
    .unknown_moment_matrix(problem, theta),
    error = function(condition) NULL
  )
  if (is.null(moments) || length(xi) != ncol(moments)) {
    return(list(value = Inf, df_parameter = NA_integer_,
                df_multiplier = NA_integer_))
  }
  adjusted <- sweep(moments, 2L, xi, "-")
  score <- max(
    sum(colMeans(adjusted)^2) / ncol(adjusted),
    .Machine$double.xmin
  )
  df_parameter <- sum(abs(parameter) > support_tolerance)
  df_multiplier <- sum(abs(stage$lambda) > support_tolerance)
  value <- log(score) +
    (df_parameter + df_multiplier) * log(nrow(adjusted)) / nrow(adjusted)
  list(
    value = if (is.finite(value)) value else Inf,
    df_parameter = df_parameter,
    df_multiplier = df_multiplier
  )
}

.tuning_candidate_certified <- function(fit) {
  if (!is(fit, "ELresult")) return(FALSE)
  isTRUE(diagnose(fit)$usable)
}

.tuning_candidate_quality <- function(fit) {
  if (!is(fit, "ELresult")) return("failed")
  as.character(diagnose(fit)$quality)
}

.select_tuning_index <- function(candidates, eligibility, tie_break,
                                 tolerance) {
  admissible <- is.finite(candidates$BIC)
  if (identical(eligibility, "certified")) {
    admissible <- admissible & candidates$certified
  } else if (identical(eligibility, "approximate")) {
    admissible <- admissible & candidates$quality %in%
      c("strict-certified", "balanced-approximate")
  }
  indices <- which(admissible)
  if (!length(indices)) return(list(selected = integer(0), ties = integer(0)))
  best <- min(candidates$BIC[indices])
  threshold <- tolerance * max(1, abs(best))
  ties <- indices[abs(candidates$BIC[indices] - best) <= threshold]
  if (length(ties) == 1L || identical(tie_break, "first")) {
    return(list(selected = ties[1L], ties = ties))
  }
  tied <- candidates[ties, , drop = FALSE]
  complexity <- if ("df_criterion" %in% names(tied)) {
    tied$df_criterion
  } else {
    tied$df_parameter + tied$df_multiplier
  }
  minimum_complexity <- min(complexity, na.rm = TRUE)
  keep <- ties[complexity == minimum_complexity]
  if (length(keep) > 1L) {
    strength <- candidates$pi[keep] + candidates$nu[keep]
    keep <- keep[which.max(strength)]
  }
  list(selected = keep[1L], ties = ties)
}

.unknown_tuning_boundary <- function(plan, index) {
  if (!length(index)) return(FALSE)
  row <- plan[index, , drop = FALSE]
  isTRUE(row$pi_index %in% range(plan$pi_index)) ||
    isTRUE(row$nu_index %in% range(plan$nu_index))
}

.unknown_stage_candidate_rows <- function(fits, plan, problem,
                                          support_tolerance) {
  rows <- lapply(seq_along(fits), function(index) {
    entry <- fits[[index]]
    fit <- entry$fit
    bic <- .unknown_stage_bic(fit, problem, support_tolerance)
    quality <- if (is.null(fit)) {
      "failed"
    } else {
      .misspec_stage_quality(fit)$level
    }
    data.frame(
      tuning_index = index,
      xi_tuning = plan$xi_tuning[index],
      lambda_tuning = plan$lambda_tuning[index],
      pi = plan$pi[index],
      nu = plan$nu[index],
      BIC = bic$value,
      df_parameter = bic$df_parameter,
      df_multiplier = bic$df_multiplier,
      converged = if (is.null(fit)) FALSE else isTRUE(fit$converged),
      certified = if (is.null(fit)) FALSE else .misspec_stage_certified(fit),
      quality = quality,
      approximate = identical(quality, "balanced-approximate"),
      status = if (is.null(fit)) "error" else as.character(fit$status),
      error = entry$error,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

.tuning_index_task <- function(worker, data) {
  # Send only the immutable candidate inputs and one namespace function.
  task <- function(index) worker(index, data)
  environment(task) <- list2env(list(worker = worker, data = data),
                                parent = baseenv())
  task
}

.tuning_unknown_stage_candidate <- function(index, data) {
  if (isTRUE(data$verbose)) {
    message("Fitting ", data$stage, " tuning candidate ", index,
            " of ", nrow(data$plan), ".")
  }
  error <- ""
  fit <- tryCatch(
    .unknown_stage_fit(
      data$object, data$stage, data$initial_parameter,
      initial_theta = data$initial_theta,
      pi = data$plan$pi[index], nu = data$plan$nu[index],
      misspecification = data$misspecification, control = data$control,
      solveropt = data$solveropt, verbose = data$verbose
    ),
    error = function(condition) {
      error <<- conditionMessage(condition)
      NULL
    }
  )
  list(fit = fit, error = error)
}

.tune_unknown_validity <- function(object, grid, criterion, eligibility,
                                   tie_break, support_tolerance,
                                   bic_tolerance, control, solveropt,
                                   verbose, stage_transition,
                                    prepared_start, parallel_eligible = TRUE) {
  misspecification <- object@misspecification
  plans <- tuning_plan(object, grid)
  theta_start <- prepared_start$value
  moments <- .unknown_moment_matrix(object, theta_start)
  initial_parameter <- c(theta_start, colMeans(moments))

  fit_stage <- function(stage, plan, initial_parameter,
                        initial_theta = NULL) {
    task <- .tuning_index_task(.tuning_unknown_stage_candidate, list(
      object = object, stage = stage, plan = plan,
      initial_parameter = initial_parameter, initial_theta = initial_theta,
      misspecification = misspecification, control = control,
      solveropt = solveropt, verbose = verbose
    ))
    .hdel_parallel_map(
      seq_len(nrow(plan)), task, control, object,
      eligible = parallel_eligible && !isTRUE(verbose)
    )
  }

  initial_jobs <- fit_stage(
    "initial", plans$initial, initial_parameter
  )
  initial_entries <- initial_jobs$values
  initial_candidates <- .unknown_stage_candidate_rows(
    initial_entries, plans$initial, object, support_tolerance
  )
  initial_candidates$transition_eligible <- vapply(
    initial_entries, function(entry) .misspec_stage_transition_eligible(
      entry$fit, stage_transition, object, ncol(moments), misspecification, control
    ), logical(1)
  )
  initial_eligible <- initial_candidates
  initial_eligible$BIC[!initial_eligible$transition_eligible] <- Inf
  initial_selected <- .select_tuning_index(
    initial_eligible, "finite", tie_break, bic_tolerance
  )
  initial_unfiltered <- .select_tuning_index(
    initial_candidates, "finite", tie_break, bic_tolerance
  )
  if (!length(initial_selected$selected)) {
    return(new(
      "ELTuningResult",
      candidates = initial_candidates,
      fits = lapply(initial_entries, `[[`, "fit"),
      selected = integer(0),
      selected_fit = NULL,
      criterion = criterion,
      eligibility = eligibility,
      metadata = list(
        grid = grid,
        plan = plans,
        failed_stage = "initial",
        stage_transition_policy = stage_transition,
        initial_candidates = initial_candidates,
        initial_selected = integer(0),
        initial_unfiltered_selected =
          as.integer(initial_unfiltered$selected),
        parallel = list(initial = initial_jobs$receipt),
        tie_break = tie_break,
        support_tolerance = support_tolerance,
        bic_tolerance = bic_tolerance,
        start = prepared_start$diagnostics
      )
    ))
  }

  initial_index <- initial_selected$selected
  initial_fit <- initial_entries[[initial_index]]$fit
  if (!identical(stage_transition, "adaptive") &&
      !.misspec_stage_certified(initial_fit)) {
    warning(
      "The adaptive tuning stage is using a balanced-approximate initial fit; ",
      "candidate quality remains explicitly marked as approximate.",
      call. = FALSE
    )
  }
  initial_theta <- as.numeric(
    initial_fit$theta[seq_along(object@theta0)]
  )
  adaptive_jobs <- fit_stage(
    "adaptive", plans$adaptive, as.numeric(initial_fit$theta),
    initial_theta = initial_theta
  )
  adaptive_entries <- adaptive_jobs$values
  adaptive_candidates <- .unknown_stage_candidate_rows(
    adaptive_entries, plans$adaptive, object, support_tolerance
  )
  final_fits <- lapply(seq_along(adaptive_entries), function(index) {
    adaptive_fit <- adaptive_entries[[index]]$fit
    if (is.null(adaptive_fit)) return(NULL)
    result <- .make_unknown_validity_result(
      object, initial_fit, adaptive_fit,
      initial_tuning = list(
        pi = plans$initial$pi[initial_index],
        nu = plans$initial$nu[initial_index]
      ),
      adaptive_tuning = list(
        pi = plans$adaptive$pi[index],
        nu = plans$adaptive$nu[index]
      ),
      control = control,
      stage_transition = stage_transition
    )
    .attach_fit_configuration(
      .attach_start_diagnostics(result, prepared_start),
      object, tuning = plans$adaptive$nu[index], tau = plans$adaptive$pi[index],
      penalty = object@penalty, multiplier_penalty = object@multiplier_penalty,
      misspecification = misspecification,
      anchor = prepared_start$diagnostics$seed,
      snapshot = prepared_start$moment_snapshot
    )
  })
  adaptive_candidates$converged <- vapply(
    final_fits,
    function(fit) !is.null(fit) && isTRUE(fit@converged),
    logical(1)
  )
  adaptive_candidates$certified <- vapply(
    final_fits,
    function(fit) !is.null(fit) && .tuning_candidate_certified(fit),
    logical(1)
  )
  adaptive_candidates$quality <- vapply(
    final_fits,
    .tuning_candidate_quality,
    character(1)
  )
  adaptive_candidates$approximate <-
    adaptive_candidates$quality == "balanced-approximate"
  adaptive_selected <- .select_tuning_index(
    adaptive_candidates, eligibility, tie_break, bic_tolerance
  )
  adaptive_unfiltered <- .select_tuning_index(
    adaptive_candidates, "finite", tie_break, bic_tolerance
  )
  selected_object <- if (length(adaptive_selected$selected)) {
    final_fits[[adaptive_selected$selected]]
  } else NULL

  new(
    "ELTuningResult",
    candidates = adaptive_candidates,
    fits = final_fits,
    selected = as.integer(adaptive_selected$selected),
    selected_fit = selected_object,
    criterion = criterion,
    eligibility = eligibility,
    metadata = list(
      grid = grid,
      plan = plans,
      stage_transition_policy = stage_transition,
      initial_candidates = initial_candidates,
      initial_fits = lapply(initial_entries, `[[`, "fit"),
      initial_selected = as.integer(initial_index),
      initial_ties = as.integer(initial_selected$ties),
      initial_unfiltered_selected =
        as.integer(initial_unfiltered$selected),
      initial_boundary_selected = .unknown_tuning_boundary(
        plans$initial, initial_index
      ),
      parallel = list(initial = initial_jobs$receipt,
                      adaptive = adaptive_jobs$receipt),
      ties = as.integer(adaptive_selected$ties),
      unfiltered_selected = as.integer(adaptive_unfiltered$selected),
      unfiltered_ties = as.integer(adaptive_unfiltered$ties),
      boundary_selected = .unknown_tuning_boundary(
        plans$adaptive, adaptive_selected$selected
      ),
      tie_break = tie_break,
      support_tolerance = support_tolerance,
      bic_tolerance = bic_tolerance,
      start = prepared_start$diagnostics
    )
  )
}

.tuning_known_candidate <- function(index, data, ...) {
  plan <- data$plan
  if (isTRUE(data$verbose)) {
    message("Fitting known-validity tuning candidate ", index,
            " of ", nrow(plan), ".")
  }
  candidate_specification <- data$object@misspecification
  candidate_specification@pi <- as.numeric(plan$pi[index])
  candidate_specification@nu <- as.numeric(plan$nu[index])
  validObject(candidate_specification)

  error <- ""
  fit <- tryCatch(
    psolve(
      data$object,
      misspecification = candidate_specification,
      stage_transition = "strict",
      control = data$control,
      solveropt = data$solveropt,
      .prepared_start = data$prepared_start,
      verbose = data$verbose,
      ...
    ),
    error = function(condition) {
      error <<- conditionMessage(condition)
      NULL
    }
  )
  bic <- if (is.null(fit)) {
    list(
      value = Inf,
      empirical_likelihood_ratio = Inf,
      df_parameter = NA_integer_,
      df_multiplier = NA_integer_,
      df_criterion = NA_integer_,
      domain_valid = FALSE,
      numerically_admissible = FALSE
    )
  } else {
    .known_validity_bic(fit, data$object, data$support_tolerance)
  }
  quality <- if (is.null(fit)) "failed" else .tuning_candidate_quality(fit)
  row <- data.frame(
    tuning_index = plan$tuning_index[index],
    xi_tuning = plan$xi_tuning[index],
    lambda_tuning = plan$lambda_tuning[index],
    pi = plan$pi[index],
    nu = plan$nu[index],
    BIC = bic$value,
    empirical_likelihood_ratio = bic$empirical_likelihood_ratio,
    df_criterion = bic$df_criterion,
    df_parameter = bic$df_parameter,
    df_multiplier = bic$df_multiplier,
    domain_valid = bic$domain_valid,
    numerically_admissible = bic$numerically_admissible,
    converged = if (is.null(fit)) FALSE else isTRUE(fit@converged),
    certified = if (is.null(fit)) FALSE else .tuning_candidate_certified(fit),
    quality = quality,
    approximate = identical(quality, "balanced-approximate"),
    status = if (is.null(fit)) "error" else fit@status,
    error = error,
    stringsAsFactors = FALSE
  )
  list(fit = fit, row = row)
}

.tune_known_validity <- function(object, grid, criterion, eligibility,
                                  tie_break, support_tolerance,
                                  bic_tolerance, control, solveropt,
                                  verbose, prepared_start, ...) {
  details <- .tuning_plan_details(object, grid)
  plan <- details$plan$single
  data <- list(object = object, plan = plan, support_tolerance = support_tolerance,
               control = control, solveropt = solveropt, verbose = verbose,
               prepared_start = prepared_start)
  has_dots <- length(substitute(list(...))) > 1L
  task <- if (has_dots) {
    function(index) .tuning_known_candidate(index, data, ...)
  } else .tuning_index_task(.tuning_known_candidate, data)
  jobs <- .hdel_parallel_map(
    seq_len(nrow(plan)), task, control, object,
    eligible = !has_dots && !isTRUE(verbose)
  )
  fits <- lapply(jobs$values, `[[`, "fit")
  candidates <- do.call(rbind, lapply(jobs$values, `[[`, "row"))
  selected <- .select_tuning_index(
    candidates, eligibility, tie_break, bic_tolerance
  )
  unfiltered <- .select_tuning_index(
    candidates, "finite", tie_break, bic_tolerance
  )
  selected_object <- if (length(selected$selected)) {
    fits[[selected$selected]]
  } else {
    NULL
  }

  new(
    "ELTuningResult",
    candidates = candidates,
    fits = fits,
    selected = as.integer(selected$selected),
    selected_fit = selected_object,
    criterion = criterion,
    eligibility = eligibility,
    metadata = list(
      grid = grid,
      plan = plan,
      parallel = list(single = jobs$receipt),
      model = "known_valid_moments",
      statistical_stages = 1L,
      bic_contract = "PEL_EL_ratio_plus_log_n_df_psi",
      bic_equation = "Culling the Herd, equation (6.2)",
      bic_counts_multiplier = FALSE,
      rate_grid_convention = if (identical(grid@rule, "custom")) {
        "user_supplied_absolute_values"
      } else {
        "unknown_validity_adaptive_SCAD_order"
      },
      ties = as.integer(selected$ties),
      unfiltered_selected = as.integer(unfiltered$selected),
      unfiltered_ties = as.integer(unfiltered$ties),
      boundary_selected = .unknown_tuning_boundary(
        plan, selected$selected
      ),
      tie_break = tie_break,
      support_tolerance = support_tolerance,
      bic_tolerance = bic_tolerance,
      start = prepared_start$diagnostics
    )
  )
}

.tuning_standard_candidate <- function(index, data, ...) {
  plan <- data$plan
  if (isTRUE(data$verbose)) {
    message("Fitting tuning candidate ", index, " of ", nrow(plan), ".")
  }
  error <- NULL
  fit <- tryCatch(
    psolve(
      data$object,
      tuning = plan$tuning[index],
      tau = plan$tau[index],
      control = data$control,
      solveropt = data$solveropt,
      .prepared_start = data$prepared_start,
      verbose = data$verbose,
      ...
    ),
    error = function(condition) {
      error <<- conditionMessage(condition)
      NULL
    }
  )
  bic <- if (is.null(fit)) {
    list(value = Inf, df_parameter = NA_integer_, df_multiplier = NA_integer_)
  } else {
    .tuning_bic(fit, data$object, data$support_tolerance)
  }
  quality <- if (is.null(fit)) "failed" else .tuning_candidate_quality(fit)
  row <- data.frame(
    tuning_index = index,
    xi_tuning = plan$xi_tuning[index],
    lambda_tuning = plan$lambda_tuning[index],
    pi = plan$pi[index],
    nu = plan$nu[index],
    BIC = bic$value,
    df_parameter = bic$df_parameter,
    df_multiplier = bic$df_multiplier,
    converged = if (is.null(fit)) FALSE else isTRUE(fit@converged),
    certified = if (is.null(fit)) FALSE else .tuning_candidate_certified(fit),
    quality = quality,
    approximate = identical(quality, "balanced-approximate"),
    status = if (is.null(fit)) "error" else fit@status,
    error = if (is.null(error)) "" else error,
    tau = plan$tau[index],
    tuning = plan$tuning[index],
    stringsAsFactors = FALSE
  )
  list(fit = fit, row = row)
}

#' @param criterion Currently only `"BIC"`. The known-valid-subset profile uses
#'   its paper-specific empirical-likelihood-ratio BIC and counts nonzero
#'   components of the augmented parameter, not nonzero multipliers. A candidate
#'   with an unbounded, work-limited, non-converged, or KKT-invalid inner solve
#'   receives infinite BIC and cannot be selected.
#' @param eligibility Select from fully certified fits, from strict or balanced
#'   approximate fits, or from all finite fits.
#' @param stage_transition Numerical gate for entering the adaptive stage of
#'   the unknown-moment-validity estimator. \code{NULL} uses the default
#'   \code{"adaptive"} rule, shared with \code{\link{psolve}}: the initial BIC ranks candidates
#'   with valid inner solutions and usable weights, without requiring their
#'   outer stationarity. Final eligibility is assessed at the second stage.
#'   \code{"strict"} requires first-stage certification; \code{"approximate"} also
#'   permits the balanced first-stage stopping criterion.
#' @param tie_break Resolve numerical BIC ties by preferring the lower-support
#'   candidate and then the stronger total penalty, or retain first-grid order.
#' @param support_tolerance Threshold used to count non-zero coefficients.
#' @param bic_tolerance Relative tolerance for identifying numerical ties.
#' @param control Optional common `SolverControl` used for every candidate.
#'   Its parallel control can schedule independent PG or misspecification
#'   candidates with portable moment inputs, and legacy OPTIM candidates when
#'   the prepared initial value is nonzero. The two stages of the
#'   unknown-validity method are scheduled separately; the selected first-stage
#'   fit still determines the second stage. BIC and candidate order are unchanged.
#' @param solveropt Optional named compatibility overrides applied uniformly to
#'   every candidate.
#' @param start_strategy Optional override of the problem's automatic or exact
#'   user-start policy. The start is prepared once and reused across the grid.
#' @param start_control Optional named overrides for start preparation.
#' @param verbose Whether to print candidate progress.
#' @rdname tune
#' @export
setMethod(
  "tune", "ELproblem",
  function(object, grid, criterion = "BIC",
           eligibility = c("certified", "approximate", "finite"),
           stage_transition = NULL,
           tie_break = c("sparser", "first"),
           support_tolerance = 1e-6, bic_tolerance = 1e-8,
           control = NULL, solveropt = list(), start_strategy = NULL,
           start_control = NULL, verbose = FALSE, ...) {
    if (identical(object@method, "HMAMIS")) {
      stop("HMAMIS does not support BIC tuning. Supply a fixed value to psolve().",
           call. = FALSE)
    }
    if (!object@method %in% c("PG", "OPTIM", "MISSPEC")) {
      stop("[tune] BIC tuning is available only for optimization methods.",
           call. = FALSE)
    }
    .check_tuning_grid(object, grid)
    criterion <- match.arg(criterion, "BIC")
    eligibility <- match.arg(eligibility)
    tie_break <- match.arg(tie_break)
    specification <- object@misspecification
    stage_transition <- .resolve_stage_transition(
      object@method, specification, stage_transition
    )
    unknown <- !is.null(specification) &&
      identical(specification@model, "unknown_moment_validity")
    has_dots <- .check_dots(
      substitute(list(...)), "tune",
      allowed = if (!unknown) c("penalty", "multiplier_penalty")
    )
    options <- list(...)
    penalty <- options$penalty %||% object@penalty
    multiplier_penalty <- options$multiplier_penalty %||% object@multiplier_penalty
    if (!is(penalty, "ELPenalty")) {
      stop("[tune] 'penalty' must be an ELPenalty object.", call. = FALSE)
    }
    .validate_legacy_penalty(object@method, penalty)
    .validate_multiplier_penalty(object@method, multiplier_penalty)
    .validate_misspecification_fit(specification, penalty, multiplier_penalty)
    if (identical(grid@rule, "custom")) {
      stages <- if (unknown) c("initial", "adaptive") else "single"
      for (stage in stages) {
        if (is.null(grid@values$pi[[stage]]) || is.null(grid@values$nu[[stage]])) {
          stop("The custom grid does not define both pi and nu for stage '",
               stage, "'.", call. = FALSE)
        }
      }
    }
    if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
      stop("[tune] 'verbose' must be TRUE or FALSE.", call. = FALSE)
    }
    if (!is.numeric(support_tolerance) || length(support_tolerance) != 1L ||
        !is.finite(support_tolerance) || support_tolerance < 0 ||
        !is.numeric(bic_tolerance) || length(bic_tolerance) != 1L ||
        !is.finite(bic_tolerance) || bic_tolerance < 0) {
      stop("Tuning-selection tolerances must be finite and non-negative.",
           call. = FALSE)
    }
    if (is.null(control)) control <- object@control
    if (!is(control, "SolverControl")) {
      stop("'control' must be a SolverControl object.", call. = FALSE)
    }
    .as_legacy_solver_options(control, solveropt)
    if (is.null(start_strategy)) start_strategy <- object@start_strategy
    start_strategy <- .validate_start_strategy(start_strategy)
    if (is.null(start_control)) {
      start_control <- object@start_control
    } else {
      start_control <- .resolve_start_control(start_control, object@start_control)
    }
    prepared_start <- .prepare_problem_start(
      object, object@theta0, strategy = start_strategy,
      start_control = start_control, method = object@method,
      solver_control = control
    )
    if (!is.null(specification)) {
      if (unknown) {
        return(.tune_unknown_validity(
          object, grid, criterion, eligibility, tie_break,
          support_tolerance, bic_tolerance, control, solveropt, verbose,
          stage_transition, prepared_start
        ))
      }
      return(.tune_known_validity(
        object, grid, criterion, eligibility, tie_break,
        support_tolerance, bic_tolerance, control, solveropt, verbose,
        prepared_start, ...
      ))
    }
    details <- .tuning_plan_details(object, grid)
    plan <- details$plan$single
    data <- list(object = object, plan = plan, support_tolerance = support_tolerance,
                 control = control, solveropt = solveropt, verbose = verbose,
                 prepared_start = prepared_start)
    task <- if (has_dots) {
      function(index) .tuning_standard_candidate(index, data, ...)
    } else .tuning_index_task(.tuning_standard_candidate, data)
    deterministic <- identical(object@method, "PG") ||
      (identical(object@method, "OPTIM") &&
       length(prepared_start$value) > 0L &&
       all(is.finite(prepared_start$value)) && any(prepared_start$value != 0))
    jobs <- .hdel_parallel_map(
      seq_len(nrow(plan)), task, control, object,
      # Keep the legacy zero-start route serial; automatic starts can jitter.
      eligible = deterministic && !has_dots && !isTRUE(verbose)
    )
    fits <- lapply(jobs$values, `[[`, "fit")
    candidates <- do.call(rbind, lapply(jobs$values, `[[`, "row"))
    selected <- .select_tuning_index(
      candidates, eligibility, tie_break, bic_tolerance
    )
    unfiltered <- .select_tuning_index(
      candidates, "finite", tie_break, bic_tolerance
    )
    boundary <- if (length(selected$selected)) {
      row <- plan[selected$selected, , drop = FALSE]
      row$pi_index %in% range(plan$pi_index) ||
        row$nu_index %in% range(plan$nu_index)
    } else FALSE
    selected_object <- if (length(selected$selected)) {
      fits[[selected$selected]]
    } else NULL
    new(
      "ELTuningResult",
      candidates = candidates,
      fits = fits,
      selected = as.integer(selected$selected),
      selected_fit = selected_object,
      criterion = criterion,
      eligibility = eligibility,
      metadata = list(
        grid = grid,
        plan = plan,
        parallel = list(single = jobs$receipt),
        ties = as.integer(selected$ties),
        unfiltered_selected = as.integer(unfiltered$selected),
        unfiltered_ties = as.integer(unfiltered$ties),
        boundary_selected = isTRUE(boundary),
        tie_break = tie_break,
        support_tolerance = support_tolerance,
        bic_tolerance = bic_tolerance,
        start = prepared_start$diagnostics
      )
    )
  }
)
