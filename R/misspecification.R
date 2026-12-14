#' Misspecification model specification
#'
#' `Misspecification()` records the statistical model separately from numerical
#' solver controls. Both supported regimes use the same problem and result
#' family. Supplying `valid_moments` selects the one-stage known-valid-subset
#' profile; omitting it selects the two-stage unknown-validity profile.
#'
#' Tuning values are supplied directly by the user. `xi_tuning` is the outer
#' auxiliary-parameter penalty, `lambda_tuning` is the multiplier penalty, and
#' `weight_floor` is the threshold appearing in the unknown-validity multiplier
#' weights. The latter defaults to one and remains fixed while `xi_tuning` and
#' `lambda_tuning` are selected. A fixed-tuning two-stage fit is
#' active for `model = "unknown_moment_validity"` when
#' `penalize_theta = FALSE`. The final estimate and its convergence status
#' are determined by the second stage. The first-stage fit must yield a
#' valid inner solution and finite adaptive weights; outer stationarity
#' of the first stage is not required by default. The
#' modified high-dimensional-theta penalty in equations (2.3)--(2.4) remains
#' explicitly gated; it is not replaced by ordinary SCAD. The known-valid-subset
#' profile uses SCAD for the uncertain auxiliary coordinates and the uncertain
#' Lagrange multipliers. Its low-dimensional theta profile requires at least
#' `length(theta0)` known-valid moments. When `penalize_theta = TRUE`, the
#' sparse high-dimensional profile permits fewer known-valid moments than
#' structural parameters, as in Section 4 of Chang, Shi and Zhang (2023).
#' For this one-stage profile, `tune()` uses the empirical-likelihood-ratio
#' BIC in their equation (6.2). It can use an absolute custom grid or the
#' package's documented B-rule SCAD candidate grid. For unknown validity,
#' `tune()` applies the A or B two-stage grids. Tuning remains an operation
#' separate from a fixed fit.
#'
#' @param model Compatibility label: either `"known_valid_moments"` or
#'   `"unknown_moment_validity"`. New code can omit it and use `validity` and
#'   `valid_moments`.
#' @param xi_tuning A finite, non-negative scalar corresponding to the paper's
#'   \eqn{\pi}; it controls the auxiliary-parameter penalty.
#' @param lambda_tuning A finite, non-negative scalar corresponding to the
#'   paper's \eqn{\nu}; it controls the multiplier penalty.
#' @param weight_floor An optional finite, non-negative scalar corresponding to
#'   the paper's \eqn{\tau}. It defaults to one for unknown moment validity and
#'   is not part of the known-valid-subset criterion.
#' @param correct_index Compatibility alias for `valid_moments`.
#' @param penalize_theta Whether to use the paper's high-dimensional parameter
#'   penalty. This changes the statistical profile, not the numerical controls.
#' @param adaptive_floor Optional non-negative stabilization floor for the
#'   reciprocal second-stage weights. Zero requests the literal paper formula;
#'   a positive value is a documented computational extension.
#' @param validity Optional user-facing regime label, either `"unknown"` or
#'   `"known_subset"`. When omitted, it is inferred from `valid_moments` or
#'   `correct_index`.
#' @param valid_moments Positive integer indices of moments known to be
#'   correctly specified. `NULL` means that moment validity is unknown.
#' @param pi,nu,tau Compatibility aliases for `xi_tuning`, `lambda_tuning`, and
#'   `weight_floor`, respectively. They should not be mixed with the new names.
#' @return An `ELMisspecification` object.
#' @inherit infer references
#' @export
Misspecification <- function(
    model = NULL,
    xi_tuning = NULL,
    lambda_tuning = NULL,
    weight_floor = NULL,
    correct_index = NULL,
    penalize_theta = TRUE,
    adaptive_floor = 0,
    validity = NULL,
    valid_moments = NULL,
    pi = NULL,
    nu = NULL,
    tau = NULL) {
  xi_tuning <- .resolve_misspec_alias(
    xi_tuning, pi, "xi_tuning", "pi"
  )
  lambda_tuning <- .resolve_misspec_alias(
    lambda_tuning, nu, "lambda_tuning", "nu"
  )
  weight_floor_supplied <- !is.null(weight_floor) || !is.null(tau)
  weight_floor <- .resolve_misspec_alias(
    weight_floor, tau, "weight_floor", "tau", required = FALSE
  )
  model_supplied <- !is.null(model)
  if (model_supplied) {
    model <- match.arg(
      model, c("unknown_moment_validity", "known_valid_moments")
    )
  }
  if (!is.null(validity)) {
    validity <- match.arg(validity, c("unknown", "known_subset"))
  }
  if (!is.null(valid_moments) && !is.null(correct_index)) {
    stop("Supply 'valid_moments' or its compatibility alias 'correct_index', not both.",
         call. = FALSE)
  }
  supplied_valid_moments <- if (is.null(valid_moments)) {
    correct_index
  } else {
    valid_moments
  }
  inferred_model <- if (length(supplied_valid_moments)) {
    "known_valid_moments"
  } else {
    "unknown_moment_validity"
  }
  validity_model <- if (is.null(validity)) NULL else if (identical(
    validity, "known_subset"
  )) {
    "known_valid_moments"
  } else {
    "unknown_moment_validity"
  }
  if (model_supplied && !is.null(validity_model) &&
      !identical(model, validity_model)) {
    stop("'model' and 'validity' describe different misspecification regimes.",
         call. = FALSE)
  }
  if (!model_supplied) {
    model <- validity_model %||% inferred_model
  }
  if (!is.null(validity_model) && !identical(model, validity_model)) {
    stop("The supplied validity information is inconsistent.", call. = FALSE)
  }
  pi <- .validate_misspec_scalar(xi_tuning, "xi_tuning")
  nu <- .validate_misspec_scalar(lambda_tuning, "lambda_tuning")
  adaptive_floor <- .validate_misspec_scalar(adaptive_floor, "adaptive_floor")
  if (!is.logical(penalize_theta) || length(penalize_theta) != 1L ||
      is.na(penalize_theta)) {
    stop("'penalize_theta' must be TRUE or FALSE.", call. = FALSE)
  }

  if (identical(model, "unknown_moment_validity")) {
    if (is.null(weight_floor)) weight_floor <- 1
    tau <- .validate_misspec_scalar(weight_floor, "weight_floor")
    if (length(supplied_valid_moments) > 0L) {
      stop("'valid_moments' must not be supplied when moment validity is unknown.",
           call. = FALSE)
    }
    correct_index <- integer(0)
  } else {
    if (weight_floor_supplied) {
      stop("'weight_floor' is not part of the known-valid-subset criterion.",
           call. = FALSE)
    }
    correct_index <- .validate_correct_index(supplied_valid_moments)
    if (length(correct_index) == 0L) {
      stop("'valid_moments' is required for the known-valid-subset model.",
           call. = FALSE)
    }
    tau <- numeric(0)
    if (adaptive_floor != 0) {
      stop("'adaptive_floor' is only used by the unknown-validity second stage.",
           call. = FALSE)
    }
  }

  new(
    "ELMisspecification",
    model = model,
    pi = pi,
    nu = nu,
    tau = tau,
    correct_index = correct_index,
    penalize_theta = penalize_theta,
    adaptive_floor = adaptive_floor
  )
}

.resolve_misspec_alias <- function(primary, alias, primary_name, alias_name,
                                    required = TRUE) {
  if (!is.null(primary) && !is.null(alias)) {
    stop(
      "Supply '", primary_name, "' or its compatibility alias '",
      alias_name, "', not both.", call. = FALSE
    )
  }
  value <- if (is.null(primary)) alias else primary
  if (isTRUE(required) && is.null(value)) {
    stop("'", primary_name, "' is required.", call. = FALSE)
  }
  value
}

.validate_misspec_scalar <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 0) {
    stop("'", name, "' must be a finite, non-negative numeric scalar.",
         call. = FALSE)
  }
  as.numeric(value)
}

.validate_correct_index <- function(index, sort_index = TRUE) {
  if (is.null(index)) return(integer(0))
  if (!.is_integer_value(index) || anyDuplicated(index)) {
    stop("'correct_index' must contain unique positive integers.", call. = FALSE)
  }
  index <- as.integer(index)
  if (sort_index) sort(index) else index
}

.resolve_stage_transition <- function(method, specification, stage_transition) {
  unknown <- identical(method, "MISSPEC") &&
    is(specification, "ELMisspecification") &&
    identical(specification@model, "unknown_moment_validity")
  if (is.null(stage_transition)) return(if (unknown) "adaptive" else "strict")
  stage_transition <- match.arg(stage_transition, c("adaptive", "strict", "approximate"))
  if (!identical(stage_transition, "strict") && !unknown) {
    stop("'stage_transition' is used only by the unknown-moment-validity two-stage estimator.",
         call. = FALSE)
  }
  stage_transition
}

.validate_misspecification_fit <- function(specification, penalty,
                                          multiplier_penalty) {
  if (is.null(specification)) return(invisible(NULL))
  if (identical(specification@model, "known_valid_moments")) {
    if (!identical(penalty@type, "SCAD")) {
      stop("The known-valid-subset paper profile fixes the outer penalty to SCAD.",
           call. = FALSE)
    }
  } else {
    if (isTRUE(specification@penalize_theta)) {
      stop(
        "The paper's modified high-dimensional-theta penalty is not active yet. ",
        "Set penalize_theta = FALSE only when the structural parameter is treated ",
        "as low-dimensional.", call. = FALSE
      )
    }
    if (!identical(penalty@type, "SCAD")) {
      stop("The unknown-validity method fixes its adaptive xi penalty to SCAD.",
           call. = FALSE)
    }
    if (!identical(multiplier_penalty@type, "L1")) {
      stop("The unknown-validity paper contract requires an L1 multiplier penalty in both stages.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

#' @rdname Misspecification
#' @exportClass ELMisspecification
setClass(
  "ELMisspecification",
  slots = list(
    model = "character",
    pi = "numeric",
    nu = "numeric",
    tau = "numeric",
    correct_index = "integer",
    penalize_theta = "logical",
    adaptive_floor = "numeric"
  ),
  prototype = list(
    model = "unknown_moment_validity",
    pi = numeric(0),
    nu = numeric(0),
    tau = numeric(0),
    correct_index = integer(0),
    penalize_theta = TRUE,
    adaptive_floor = 0
  )
)

setValidity("ELMisspecification", function(object) {
  if (length(object@model) != 1L ||
      !object@model %in% c("known_valid_moments", "unknown_moment_validity")) {
    return("The misspecification model is not supported.")
  }
  scalar_slots <- list(pi = object@pi, nu = object@nu,
                       adaptive_floor = object@adaptive_floor)
  valid_scalars <- vapply(
    scalar_slots,
    function(value) length(value) == 1L && is.finite(value) && value >= 0,
    logical(1)
  )
  if (!all(valid_scalars)) {
    return("pi, nu, and adaptive_floor must be finite and non-negative.")
  }
  if (length(object@penalize_theta) != 1L || is.na(object@penalize_theta)) {
    return("penalize_theta must be TRUE or FALSE.")
  }
  if (anyNA(object@correct_index) || any(object@correct_index <= 0L) ||
      anyDuplicated(object@correct_index)) {
    return("correct_index must contain unique positive integers.")
  }
  if (identical(object@model, "unknown_moment_validity")) {
    if (length(object@tau) != 1L || !is.finite(object@tau) || object@tau < 0) {
      return("The unknown-moment-validity model requires finite non-negative tau.")
    }
    if (length(object@correct_index)) {
      return("The unknown-moment-validity model cannot contain correct_index.")
    }
  } else {
    if (length(object@tau)) {
      return("tau is not part of the known-valid-moment model.")
    }
    if (!length(object@correct_index)) {
      return("The known-valid-moment model requires correct_index.")
    }
    if (object@adaptive_floor != 0) {
      return("adaptive_floor is only used by the unknown-validity model.")
    }
  }
  TRUE
})

setMethod("show", "ELMisspecification", function(object) {
  cat("HDEL Misspecification Model\n",
      "----------------------------\n", sep = "")
  cat("validity       :", if (identical(object@model, "known_valid_moments")) {
    "known_subset"
  } else {
    "unknown"
  }, "\n")
  cat("xi tuning      :", format(object@pi), "\n")
  cat("lambda tuning  :", format(object@nu), "\n")
  if (length(object@tau)) {
    cat("weight floor   :", format(object@tau), "\n")
  }
  if (length(object@correct_index)) {
    cat("correct moments:", paste(object@correct_index, collapse = ", "), "\n")
  }
  cat("penalize theta :", object@penalize_theta, "\n")
  if (object@adaptive_floor > 0) {
    cat("adaptive floor :", format(object@adaptive_floor), "\n")
  }
  invisible(object)
})

.misspecification_summary <- function(object) {
  if (is.null(object)) return(NULL)
  list(
    model = object@model,
    validity = if (identical(object@model, "known_valid_moments")) {
      "known_subset"
    } else {
      "unknown"
    },
    pi = object@pi,
    nu = object@nu,
    tau = object@tau,
    xi_tuning = object@pi,
    lambda_tuning = object@nu,
    weight_floor = object@tau,
    correct_index = object@correct_index,
    valid_moments = object@correct_index,
    penalize_theta = object@penalize_theta,
    adaptive_floor = object@adaptive_floor
  )
}
