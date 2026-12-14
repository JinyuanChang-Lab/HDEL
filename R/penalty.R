setClassUnion("functionORNULL", c("function", "NULL"))

#' Penalty specification for high-dimensional empirical likelihood
#'
#' Separates the statistical penalty from the numerical solver. SCAD is the
#' default for correctly specified high-dimensional empirical likelihood.
#'
#' @details The interface validates and stores SCAD, L1, and custom penalty
#'   specifications. Unsupported combinations fail explicitly rather than
#'   substituting another penalty. Explicit misspecification profiles retain
#'   their paper-defined penalties; the older MISSPEC route is a separate,
#'   unverified compatibility backend.
#'
#' @param type One of `"SCAD"`, `"L1"`, or `"custom"`.
#' @param a SCAD shape parameter; it must exceed two.
#' @param value For `Penalty()`, the value function for a custom penalty.
#'   For `problem_penalty<-`, the replacement `ELPenalty` object.
#' @param prox,zero_kkt Functions defining the proximal map and zero-coordinate
#'   stationarity bound for a custom penalty. They are required with `value`
#'   when `type = "custom"`.
#' @param object An `ELproblem` whose parameter penalty is read or replaced.
#' @param label A short label for a custom penalty.
#' @return An `ELPenalty` object.
#' @examples
#' scad <- Penalty()
#' l1 <- Penalty("L1")
#' @md
#' @export
Penalty <- function(type = c("SCAD", "L1", "custom"), a = 3.7,
                    value = NULL, prox = NULL, zero_kkt = NULL,
                    label = NULL) {
  type <- match.arg(type)
  if (identical(type, "SCAD") &&
      (length(a) != 1L || !is.finite(a) || a <= 2)) {
    stop("SCAD parameter 'a' must be a finite number greater than two.", call. = FALSE)
  }
  custom_functions <- list(value = value, prox = prox, zero_kkt = zero_kkt)
  if (identical(type, "custom") && !all(vapply(custom_functions, is.function, logical(1)))) {
    stop("Custom penalties require 'value', 'prox', and 'zero_kkt' functions.", call. = FALSE)
  }
  if (!identical(type, "custom") && any(vapply(custom_functions, Negate(is.null), logical(1)))) {
    stop("Custom functions may only be supplied when type = 'custom'.", call. = FALSE)
  }
  if (is.null(label)) {
    label <- type
  }
  if (!is.character(label) || length(label) != 1L || !nzchar(label)) {
    stop("'label' must be one non-empty character string.", call. = FALSE)
  }

  new(
    "ELPenalty",
    type = type,
    a = as.numeric(a),
    value = value,
    prox = prox,
    zero_kkt = zero_kkt,
    label = label
  )
}

#' @rdname Penalty
#' @exportClass ELPenalty
setClass(
  "ELPenalty",
  slots = list(
    type = "character",
    a = "numeric",
    value = "functionORNULL",
    prox = "functionORNULL",
    zero_kkt = "functionORNULL",
    label = "character"
  ),
  prototype = list(
    type = "SCAD",
    a = 3.7,
    value = NULL,
    prox = NULL,
    zero_kkt = NULL,
    label = "SCAD"
  )
)

setMethod("show", "ELPenalty", function(object) {
  cat("HDEL Penalty\n",
      "-------------\n", sep = "")
  cat("type :", object@type, "\n")
  if (identical(object@type, "SCAD")) {
    cat("a    :", object@a, "\n")
  }
  cat("label:", object@label, "\n")
})

.penalty_summary <- function(penalty) {
  list(type = penalty@type, label = penalty@label, a = penalty@a)
}

.validate_legacy_penalty <- function(method, penalty) {
  if (!method %in% c("PG", "OPTIM")) {
    return(invisible(TRUE))
  }
  if (!identical(penalty@type, "SCAD") || !isTRUE(all.equal(penalty@a, 3.7))) {
    stop(
      "The compatibility optimization backend currently implements only ",
      "Penalty('SCAD', a = 3.7). The requested penalty is recorded by the ",
      "refactored interface but is not yet connected to that backend.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.validate_multiplier_penalty <- function(method, penalty) {
  if (!is(penalty, "ELPenalty")) {
    stop("The multiplier penalty must be an ELPenalty object.", call. = FALSE)
  }
  if (identical(penalty@type, "custom")) {
    stop(
      "Custom multiplier penalties are not connected to an inner solver.",
      call. = FALSE
    )
  }
  if (!penalty@type %in% c("L1", "SCAD")) {
    stop("The multiplier penalty must be L1 or SCAD.", call. = FALSE)
  }
  if (identical(penalty@type, "SCAD") && !identical(method, "PG")) {
    stop(
      "The experimental SCAD multiplier backend is available only for ",
      "method = 'PG'. Explicit misspecification profiles select their ",
      "paper-defined multiplier penalties internally.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
