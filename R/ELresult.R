#' High-dimensional empirical likelihood results
#'
#' Common S4 result classes for optimization, sampling, and
#' misspecification-aware empirical likelihood fits.
#'
#' @section Common slots:
#' \describe{
#' \item{\code{theta}}{Estimated parameter vector.}
#' \item{\code{lambda}}{Estimated empirical-likelihood multiplier.}
#' \item{\code{theta_draws}}{Stored optimization path or sampling draws.}
#' \item{\code{method}}{Computational method.}
#' \item{\code{niter}}{Reported work or iteration count.}
#' \item{\code{status}}{Solver status under the common result contract.}
#' \item{\code{converged}}{Logical convergence assessment, or \code{NA} if the
#' backend did not carry out the required checks.}
#' \item{\code{diagnostics}}{Named diagnostic and configuration metadata.}
#' }
#' @section Misspecification slots:
#' \describe{
#' \item{\code{xi}}{Estimated misspecification adjustment.}
#' \item{\code{B_path}}{Stored joint parameter path.}
#' \item{\code{val_iter}}{Objective path.}
#' \item{\code{stages}}{Named initial- and adaptive-stage records for a two-stage fit.}
#' \item{\code{correct_index}, \code{mis_index}}{Moment indices classified by the
#' misspecification procedure.}
#' }
#' @aliases ELresultMISSPEC-class show,ELresult-method show,ELresultMISSPEC-method
setClass("ELresult",
         slots = list(theta = "numeric",
                      lambda = "numeric",
                      theta_draws = "matrix",
                      method = "character",
                      niter = "integer",
                      status = "character",
                      converged = "logical",
                      diagnostics = "list"),
         prototype = list(theta = numeric(0),
                          lambda = numeric(0),
                          theta_draws = matrix(numeric(0), 0, 0),
                          method = "",
                          niter = 0L,
                          status = "not_assessed",
                          converged = NA,
                          diagnostics = list()),
         contains = "VIRTUAL")

setMethod("show", "ELresult", function(object) {
  cat("Empirical Likelihood Result\n",
      "---------------------------\n")
  cat("method :", object@method, "\n")
  if(length(object@theta)<=5) cat("theta: ", format(object@theta), "\n")
  else cat("theta (first 5):", format(head(object@theta, 5)), "\n")
  if(length(object@lambda)<=5)
    cat("lambda: ", format(object@lambda), "\n")
  else cat("lambda (first 5):", format(head(object@lambda, 5)), "\n")
  cat("Iterations  :", object@niter, "\n")
  cat("Status      :", object@status, "\n")
  if (!is.na(object@converged)) {
    cat("Converged   :", object@converged, "\n")
  }
  if (length(object@diagnostics$quality)) {
    cat("Quality     :", object@diagnostics$quality, "\n")
  }
})


setClass("ELresultMH",
         contains = "ELresult",
         slots = list(accept_rio = "numeric"),
         prototype = list(accept_rio = numeric(0)),
         )


setMethod("show", "ELresultMH", function(object) {
    callNextMethod()
    cat("Overall acceptance:",
        formatC(100 * acceptance_rate(object, "overall"), digits = 2,
                format = "f"), "%\n")
    sampling_rate <- acceptance_rate(object, "sampling")
    if (is.finite(sampling_rate)) {
      cat("Sampling acceptance:",
          formatC(100 * sampling_rate, digits = 2, format = "f"), "%\n")
    }
})

setClass("ELresultMAMIS",
         contains = "ELresult",
         slots = list(weights = "numeric", log_weights = "numeric"),
         prototype = list(weights = numeric(0), log_weights = numeric(0))
)


setMethod("show", "ELresultMAMIS", function(object) {
  callNextMethod()
  cat("Stored importance draws:", ncol(object@theta_draws), "\n")
})

#' High-dimensional multiple importance sampling result
#'
#' An S4 result from [psolve()] with `method = "HMAMIS"`. The inherited
#' parameter-by-draw matrix stores the full draws in sampling order. The
#' inherited coefficient vector is the sparse Equation (4) estimate. The
#' support is selected from the ordinary estimate at the fitted threshold.
#' Use [parameter_draws()], [coef()], [importance_weights()], and
#' [selected_parameters()] to retrieve these results.
#'
#' @details
#' Printing shows the fit status, numerical checks, draw and batch counts,
#' and a preview of the selected coefficients. The full draws and weights
#' remain available for optional post-fit calculations without a
#' result-storage setting.
#'
#' @slot ordinary_mean Ordinary importance-weighted parameter estimate.
#' @slot support One-based indices selected from the ordinary estimate.
#' @slot ordinary_log_weights Unnormalized ordinary log weights in draw order.
#' @slot eq4_log_weights Unnormalized Equation (4) log weights in draw order.
#' @slot batch One-based batch index for every draw.
#' @seealso [psolve()], [parameter_draws()], [diagnose()]
#' @name ELresultHMAMIS-class
#' @md
#' @exportClass ELresultHMAMIS
setClass(
  "ELresultHMAMIS", contains = "ELresult",
  slots = c(
    ordinary_mean = "numeric", support = "integer",
    ordinary_log_weights = "numeric", eq4_log_weights = "numeric",
    batch = "integer"
  ),
  prototype = list(
    method = "HMAMIS", ordinary_mean = numeric(0), support = integer(0),
    ordinary_log_weights = numeric(0), eq4_log_weights = numeric(0),
    batch = integer(0)
  )
)

setValidity("ELresultHMAMIS", function(object) {
  p <- nrow(object@theta_draws)
  n <- ncol(object@theta_draws)
  if (!identical(object@method, "HMAMIS") || length(object@batch) != n ||
      anyNA(object@batch) || any(object@batch < 1L) ||
      is.unsorted(object@batch)) {
    return("HMAMIS draws and batch indices must agree and be in sampling order.")
  }
  if (anyNA(object@support) || any(object@support < 1L | object@support > p) ||
      is.unsorted(object@support, strictly = TRUE)) {
    return("HMAMIS support must contain sorted, distinct parameter indices.")
  }
  if (isTRUE(object@diagnostics$certified)) {
    log_weights_valid <- function(log_weights) {
      length(log_weights) == n && !anyNA(log_weights) &&
        all(log_weights < Inf) && any(is.finite(log_weights))
    }
    if (!p || !n || any(!is.finite(object@theta_draws)) ||
        length(object@theta) != p || any(!is.finite(object@theta)) ||
        length(object@ordinary_mean) != p || any(!is.finite(object@ordinary_mean)) ||
        !log_weights_valid(object@ordinary_log_weights) ||
        !log_weights_valid(object@eq4_log_weights)) {
      return("A certified HMAMIS fit requires finite estimates and both complete weight vectors.")
    }
    outside <- setdiff(seq_len(p), object@support)
    if (any(object@theta[outside] != 0)) {
      return("The HMAMIS estimate must be zero outside the selected support.")
    }
  }
  TRUE
})

setMethod("show", "ELresultHMAMIS", function(object) {
  cat("High-Dimensional Empirical Likelihood Fit\n",
      "-----------------------------------------\n", sep = "")
  scheme <- object@diagnostics$scheme
  cat("Method            :", "HMAMIS",
      if (length(scheme)) paste0("(", scheme, ")") else "", "\n")
  cat("Status            :", object@status, "\n")
  certified <- isTRUE(object@diagnostics$certified)
  cat("Numerical checks  :", if (certified) "passed" else "not passed", "\n")
  cat("Draws / batches   :", ncol(object@theta_draws), "/", object@niter, "\n")
  if (certified) {
    cat("Selected parameters:", length(object@support), "of", length(object@theta), "\n")
    if (length(object@support)) {
      shown <- utils::head(object@support, 5L)
      estimate <- object@theta[shown]
      if (is.null(names(estimate))) names(estimate) <- paste0("theta", shown)
      cat("\nSparse estimates", if (length(shown) < length(object@support)) {
        paste0(" (first ", length(shown), " selected)")
      }, ":\n", sep = "")
      print(estimate)
    }
  }
})

.make_hmamis_result <- function(theta, draws, ordinary_mean, support,
                               ordinary_log_weights, eq4_log_weights, batch,
                               status, certified, diagnostics = list()) {
  diagnostics$certified <- isTRUE(certified)
  diagnostics$sampling_usable <- isTRUE(certified)
  diagnostics$quality <- if (isTRUE(certified)) {
    "sampling-completed"
  } else {
    "sampling-failed"
  }
  new(
    "ELresultHMAMIS", theta = theta, theta_draws = draws, method = "HMAMIS",
    niter = as.integer(length(unique(batch))), status = status,
    converged = NA, diagnostics = diagnostics, ordinary_mean = ordinary_mean,
    support = as.integer(support), ordinary_log_weights = ordinary_log_weights,
    eq4_log_weights = eq4_log_weights, batch = as.integer(batch)
  )
}

.sampling_collection_status <- function(requested, completed) {
  if (requested == 0L || completed == 0L) return("failed")
  if (completed == requested) return("completed")
  "partial_failure"
}

#' Multi-chain MH result
#'
#' Stores independent MH computations without discarding successful chains
#' when another chain raises an R-level error. Monte Carlo diagnostics are
#' computed from the successful retained chains, while any failed chain keeps
#' the overall computation quality from being marked ready.
#'
#' @slot chains Named list of `ELresultMH` objects or `NULL` failures.
#' @slot seeds Integer seed used for each requested chain.
#' @slot initial_values Parameter-by-chain matrix of starting values.
#' @slot records Per-chain status, numerical quality, and error message.
#' @slot status Collection status: `"completed"`, `"partial_failure"`, or
#'   `"failed"`.
#' @slot diagnostics Collection-level execution metadata.
#' @exportClass ELresultMHChains
setClass(
  "ELresultMHChains",
  slots = list(
    chains = "list",
    seeds = "integer",
    initial_values = "matrix",
    records = "data.frame",
    status = "character",
    diagnostics = "list"
  ),
  prototype = list(
    chains = list(),
    seeds = integer(0),
    initial_values = matrix(numeric(0), 0, 0),
    records = data.frame(),
    status = "failed",
    diagnostics = list()
  )
)

setValidity("ELresultMHChains", function(object) {
  requested <- length(object@chains)
  if (length(object@seeds) != requested ||
      ncol(object@initial_values) != requested ||
      nrow(object@records) != requested) {
    return("chains, seeds, initial values, and records must have equal counts.")
  }
  required_records <- c("chain", "seed", "status", "quality", "usable", "error")
  if (!all(required_records %in% names(object@records))) {
    return("The chain record is missing required columns.")
  }
  if (anyNA(object@seeds) || any(object@seeds <= 0L) ||
      anyDuplicated(object@seeds)) {
    return("Chain seeds must be distinct positive integers.")
  }
  if (any(!is.finite(object@initial_values))) {
    return("Every stored starting value must be finite.")
  }
  valid_fit <- vapply(
    object@chains,
    function(fit) is.null(fit) || is(fit, "ELresultMH"),
    logical(1)
  )
  if (!all(valid_fit)) {
    return("Every non-missing chain must be an ELresultMH object.")
  }
  dimensions <- vapply(
    object@chains[!vapply(object@chains, is.null, logical(1))],
    function(fit) length(fit@theta), integer(1)
  )
  if (length(dimensions) && any(dimensions != nrow(object@initial_values))) {
    return("Every completed chain must match the starting-value dimension.")
  }
  if (length(object@status) != 1L ||
      !object@status %in% c("completed", "partial_failure", "failed")) {
    return("Invalid multi-chain status.")
  }
  completed <- sum(!vapply(object@chains, is.null, logical(1)))
  expected_status <- .sampling_collection_status(requested, completed)
  if (!identical(object@status, expected_status)) {
    return("The multi-chain status is inconsistent with the stored chains.")
  }
  TRUE
})

setMethod("show", "ELresultMHChains", function(object) {
  cat("HDEL MH Chain Collection\n",
      "-------------------------\n", sep = "")
  cat("requested chains:", length(object@chains), "\n")
  cat("completed chains:", sum(!vapply(object@chains, is.null, logical(1))),
      "\n")
  cat("status          :", object@status, "\n")
  cat("Use sampling_diagnostics() for chain diagnostics.\n")
})

#' Repeated MAMIS result
#'
#' Stores independent MAMIS computations without discarding successful runs
#' when another run raises an R-level error. Each fitted run keeps its original
#' numerical and importance-weight diagnostics. Cross-run estimate dispersion
#' is descriptive and does not impose a model-specific convergence threshold.
#'
#' @slot runs Named list of `ELresultMAMIS` objects or `NULL` failures.
#' @slot seeds Integer seed used for each requested run.
#' @slot initial_values Parameter-by-run matrix of starting values.
#' @slot records Per-run status, numerical quality, weight stability, and
#'   error message.
#' @slot status Collection status: `"completed"`, `"partial_failure"`, or
#'   `"failed"`.
#' @slot diagnostics Collection-level execution metadata.
#' @exportClass ELresultMAMISRuns
setClass(
  "ELresultMAMISRuns",
  slots = list(
    runs = "list",
    seeds = "integer",
    initial_values = "matrix",
    records = "data.frame",
    status = "character",
    diagnostics = "list"
  ),
  prototype = list(
    runs = list(),
    seeds = integer(0),
    initial_values = matrix(numeric(0), 0, 0),
    records = data.frame(
      run = integer(0), seed = integer(0), status = character(0),
      quality = character(0), usable = logical(0), ess = numeric(0),
      ess_fraction = numeric(0), maximum_normalized_weight = numeric(0),
      error = character(0), stringsAsFactors = FALSE
    ),
    status = "failed",
    diagnostics = list()
  )
)

setValidity("ELresultMAMISRuns", function(object) {
  requested <- length(object@runs)
  if (length(object@seeds) != requested ||
      ncol(object@initial_values) != requested ||
      nrow(object@records) != requested) {
    return("runs, seeds, initial values, and records must have equal counts.")
  }
  required_records <- c(
    "run", "seed", "status", "quality", "usable", "ess",
    "ess_fraction", "maximum_normalized_weight", "error"
  )
  if (!all(required_records %in% names(object@records))) {
    return("The MAMIS run record is missing required columns.")
  }
  if (requested &&
      (!identical(as.integer(object@records$run), seq_len(requested)) ||
       !identical(as.integer(object@records$seed), object@seeds))) {
    return("The MAMIS run record indices and seeds must match the collection.")
  }
  if (anyNA(object@seeds) || any(object@seeds <= 0L) ||
      anyDuplicated(object@seeds)) {
    return("MAMIS run seeds must be distinct positive integers.")
  }
  if (any(!is.finite(object@initial_values))) {
    return("Every stored starting value must be finite.")
  }
  valid_fit <- vapply(
    object@runs,
    function(fit) is.null(fit) || is(fit, "ELresultMAMIS"),
    logical(1)
  )
  if (!all(valid_fit)) {
    return("Every non-missing run must be an ELresultMAMIS object.")
  }
  missing_fit <- vapply(object@runs, is.null, logical(1))
  if (requested &&
      (any(missing_fit & object@records$status != "R_error") ||
       any(!missing_fit & object@records$status == "R_error"))) {
    return("The MAMIS run records must identify every R-level failure.")
  }
  for (field in c("ess", "ess_fraction", "maximum_normalized_weight")) {
    values <- object@records[[field]]
    if (!is.numeric(values) ||
        any(!is.na(values) & !is.finite(values))) {
      return("Stored MAMIS weight diagnostics must be finite or missing.")
    }
  }
  if (any(!is.na(object@records$ess) & object@records$ess <= 0) ||
      any(!is.na(object@records$ess_fraction) &
          (object@records$ess_fraction <= 0 |
           object@records$ess_fraction > 1)) ||
      any(!is.na(object@records$maximum_normalized_weight) &
          (object@records$maximum_normalized_weight <= 0 |
           object@records$maximum_normalized_weight > 1))) {
    return("Stored MAMIS weight diagnostics are outside their valid ranges.")
  }
  dimensions <- vapply(
    object@runs[!vapply(object@runs, is.null, logical(1))],
    function(fit) length(fit@theta), integer(1)
  )
  if (length(dimensions) && any(dimensions != nrow(object@initial_values))) {
    return("Every completed run must match the starting-value dimension.")
  }
  if (length(object@status) != 1L ||
      !object@status %in% c("completed", "partial_failure", "failed")) {
    return("Invalid repeated-MAMIS status.")
  }
  completed <- sum(!missing_fit)
  expected_status <- .sampling_collection_status(requested, completed)
  if (!identical(object@status, expected_status)) {
    return("The repeated-MAMIS status is inconsistent with the stored runs.")
  }
  TRUE
})

setMethod("show", "ELresultMAMISRuns", function(object) {
  cat("HDEL MAMIS Run Collection\n",
      "--------------------------\n", sep = "")
  cat("requested runs:", length(object@runs), "\n")
  cat("completed runs:", sum(!vapply(object@runs, is.null, logical(1))),
      "\n")
  cat("status        :", object@status, "\n")
  cat("Use sampling_diagnostics() for run diagnostics.\n")
})

setClass("ELresultOPTIM",
         contains = "ELresult",
         slots = list(losses = "numeric"),
         prototype = list(losses = numeric(0))
)


setMethod("show", "ELresultOPTIM", function(object) {
  callNextMethod()
})


#' @exportClass ELresultMISSPEC
setClass("ELresultMISSPEC",
         contains = "ELresult",
         slots = list(xi = "numeric",
                      B_path = "matrix",
                      val_iter = "numeric",
                      stages = "list",
                      correct_index = "integer",
                      mis_index = "integer",
                      known_valid_index = "integer",
                      uncertain_index = "integer",
                      selected_valid_index = "integer",
                      selected_invalid_index = "integer",
                      xi_index = "integer"),
         prototype = list(xi = numeric(0),
                          B_path = matrix(numeric(0), 0, 0),
                          val_iter = numeric(0),
                          stages = list(),
                          correct_index = integer(0),
                          mis_index = integer(0),
                          known_valid_index = integer(0),
                          uncertain_index = integer(0),
                          selected_valid_index = integer(0),
                          selected_invalid_index = integer(0),
                          xi_index = integer(0)))

setMethod("show", "ELresultMISSPEC", function(object) {
  if (identical(object@diagnostics$certification_scope, "adaptive")) {
    cat("Two-stage empirical likelihood fit\n")
    cat("Status:", object@status, "\n")
    if (isTRUE(object@converged)) {
      cat("Final coefficients:\n")
      print(object@theta)
      cat("Moments flagged as invalid (1-based):",
          if (length(object@selected_invalid_index)) {
            paste(object@selected_invalid_index, collapse = ", ")
          } else "(none)", "\n")
    }
    return(invisible(object))
  }
  callNextMethod()
  if (length(object@xi)) {
    cat("xi (first 5):", format(head(object@xi, 5)), "\n")
  } else {
    cat("xi: (empty)\n")
  }
  if (nrow(object@B_path) && ncol(object@B_path)) {
    cat("Stored B path with", ncol(object@B_path), "iterations\n")
  }
  if (length(object@stages)) {
    stage_status <- vapply(
      object@stages,
      function(stage) if (is.null(stage)) "not_run" else stage$status,
      character(1)
    )
    cat("Stage status:",
        paste(paste(names(stage_status), stage_status, sep = "="),
              collapse = ", "), "\n")
  }
  if (length(object@known_valid_index)) {
    cat("Known-valid constraints (1-based):",
        paste(object@known_valid_index, collapse = ", "), "\n")
  }
  if (length(object@selected_valid_index)) {
    cat("Selected valid constraints (1-based):",
        paste(object@selected_valid_index, collapse = ", "), "\n")
  }
  if (length(object@selected_invalid_index)) {
    cat("Selected invalid constraints (1-based):",
        paste(object@selected_invalid_index, collapse = ", "), "\n")
  }
})



setClass("ELresultLAM",
         contains = "ELresult",
         slots = list(converge = "logical"),
         prototype = list(converge = FALSE)
)

setMethod("show", "ELresultLAM", function(object) {
  cat("Lambda Result\n",
      "---------------------------\n")
  cat("Method :", object@method, "\n")
  if(length(object@theta)<=5) cat("theta: ", format(object@theta), "\n")
  else cat("theta (first 5):", format(head(object@theta, 5)), "\n")
  if(length(object@lambda)<=5)
    cat("Estimated lambda: ", format(object@lambda), "\n")
  else cat("Estimated lambda (first 5):", format(head(object@lambda, 5)), "\n")
  cat("Iterations  :", object@niter, "\n")
  cat("Converge  :", object@converge, "\n")
})
