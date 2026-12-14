#' Numerical control for HDEL solvers
#'
#' Creates one numerical control contract for HDEL optimization and sampling
#' profiles.
#'
#' @param accuracy Either \code{"balanced"} or \code{"accurate"}.
#' @param inner Named overrides for the interior-point multiplier solver.
#' @param outer Named overrides shared by all optimization-based estimators.
#' @param sampling Named overrides for the sampling solvers.
#' @param hmamis Optional named overrides for the HMAMIS proposal and batch schedule.
#' @param parallel Named list with optional \code{workers}, either \code{"auto"}
#'   (the default) or a positive integer worker limit.
#' @return A \code{SolverControl} object.
#' @details
#' HMAMIS uses \code{hmamis$scheme = "soft"} by default. Set it to \code{"hard"}
#' for the hard proposal. \code{hmamis$support_threshold} defaults to 0.01 and is
#' applied to the ordinary weighted mean. By default HMAMIS uses
#' \code{sampling$mamis_iterations}, \code{sampling$initial_batch_size}, and
#' \code{sampling$batch_increment} for its batch schedule. An explicit positive
#' integer vector \code{hmamis$batch_sizes} overrides that schedule.
#' HMAMIS does not support \code{sampling$bounds}. The RHS prior's support is
#' part of the sampling target.
#'
#' The balanced preset is intended for routine use and may return an approximate
#' solution with explicit diagnostics. The accurate preset increases iteration
#' budgets while retaining the same general-purpose, scale-aware stopping
#' tolerances. This avoids treating an arbitrarily tighter tolerance as
#' universally appropriate for nonconvex high-dimensional profiles. Users who
#' require a particular numerical threshold can override it explicitly.
#' Statistical stages may change the profile objective, user-supplied tuning
#' values, weights, penalty, or projection, but they do not receive separate
#' numerical presets.
#'
#' The outer block records a diagnostic trace every \code{trace_interval}
#' accepted correction iterations and at termination.
#' \code{step_initialization = "reset"} restarts backtracking from
#' \code{initial_step}; \code{"previous"} is an opt-in diagnostic strategy that
#' starts one backtracking level above the preceding accepted step.
#' \code{"controlled"} reuses the accepted step and attempts one backtracking-level
#' expansion only after \code{step_growth_interval} consecutive acceptances
#' without backtracking. \code{"safeguarded"} applies the same reuse rule, but
#' refreshes the search from \code{initial_step} after
#' \code{safeguard_refresh_interval} stationarity checks without the relative
#' improvement specified by \code{safeguard_improvement_tolerance}. If a search
#' started below \code{initial_step} finds valid inner solutions but no sufficient
#' decrease, it makes one deterministic retry from \code{initial_step}. These
#' safeguards leave the objective, penalty, proximal map, and convergence criteria
#' unchanged. A requested accelerator must leave inner-evaluation work
#' for the deterministic stationarity correction.
#' \code{correction_metric = "identity"} selects the
#' reference scalar metric. \code{"frozen_accelerator"} is an experimental route
#' that freezes the final bounded accelerator scale and uses it consistently in
#' the true-gradient forward step, proximal map, and sufficient-decrease test.
#'
#' \code{approximate_stationarity_factor} affects only the reported numerical
#' quality tier and an explicitly requested approximate two-stage transition. It
#' does not change the fitted objective or stopping rule. A balanced-approximate
#' fit must have an outer-stationarity residual no larger than this factor times
#' the recorded stationarity threshold. Both presets use factor 50 by default;
#' users may request a stricter reporting tier explicitly.
#'
#' For MH, \code{burn_in = "auto"} resolves to half of
#' \code{mh_iterations}; a non-negative integer, including zero, requests that
#' exact warm-up length. \code{mh_thinning} is a positive integer that retains
#' every requested post-warm-up transition; its default is one and it must leave
#' at least one retained draw. \code{mh_proposal_scale = "auto"} retains the
#' dimension-aware default initial random-walk standard deviation; a positive
#' number supplies it directly. \code{mamis_initial_covariance_scale} multiplies
#' the identity covariance used by the first MAMIS proposal.
#' MH and MAMIS do not restrict the parameter domain by default.
#' Set \code{sampling$bounds} to a numeric pair
#' \code{c(lower, upper)} for a common interval, or a two-column matrix
#' with one row per parameter in model order. Endpoints are included; use
#' \code{-Inf} or \code{Inf} for an unrestricted side. The legacy
#' \code{parameter_norm} and finite \code{parameter_bound} remain available
#' as an alternative and cannot be combined with the interval.
#' MAMIS parameterizes
#' \eqn{T_{df}(\mu,\Sigma)} by its covariance, so
#' \code{degrees_of_freedom} must exceed two. The default of three
#' follows Chang, Tang and Zhu (2025).
#' \code{mamis_stage_minimum_ess_fraction} and
#' \code{mamis_degeneracy_patience} define persistent stagewise weight
#' degeneracy. The default \code{mamis_degeneracy_action = "warn"} records and
#' warns once while leaving the target and final weighting formula unchanged;
#' \code{"stop"} terminates that fit. \code{covariance_regularization} and
#' \code{mamis_covariance_condition_limit} define the recoverable proposal
#' covariance path. Eigenvalue flooring, additional ridge regularization, and
#' fallback to the preceding valid covariance are recorded for every stage.
#' \code{acceptance_rate_range},
#' the MAMIS \code{minimum_ess_fraction}, and
#' \code{maximum_inner_failure_fraction} affect reported diagnostics only; they
#' do not alter proposals, importance weights, or estimates.
#'
#' @section Parallel execution:
#' Use \code{parallel = list(workers = 1L)} to force serial execution.
#' The default \code{"auto"} selects workers only for eligible work where it
#' expects them to pay for startup and data transfer. For independent fits,
#' it times the first actual task in the calling session and reuses its result.
#' An explicit worker limit of two or more bypasses this timing gate, not the
#' eligibility and resource checks. The current backends use at most four
#' workers except for HMAMIS prior-density work and eligible multiplier
#' profiles. HMAMIS can use more native threads when enough CPUs and
#' independent work are available. Moment callbacks still run on the calling
#' thread in draw order. The native profile uses bounded blocks, checks its
#' results against the scalar implementation, and repairs unsuccessful points
#' on the caller in draw order.
#'
#' \code{mh_chains()} and \code{mamis_runs()} can execute independent chains
#' or runs concurrently. \code{tune()} can execute independent candidates
#' concurrently for PG and the supported misspecification routes. In the
#' two-stage route, the first-stage selection is completed in the calling
#' session before any second-stage candidate is fitted. Each fit still uses
#' the same inner solver, starts, seeds, numerical criteria, and result order.
#' Transitions within an MH chain and the adaptive batches of a MAMIS run stay
#' sequential. Independent OPTIM tuning candidates can run concurrently when
#' the actual prepared start is nonzero. Zero starts retain OPTIM's original
#' serial jitter and random-number stream.
#'
#' Parallel collections require the optional \pkg{processx} package and known
#' fixed numeric designs, such as package-provided structured moments or a
#' single regression-formula moment. Ordinary arithmetic formula lists
#' with finite numeric data and no live evaluation can also use process
#' workers. Other formula lists, user moment functions, and custom priors
#' are evaluated serially. Requests for live verbose output
#' or a nondefault warning policy also remain serial. Collection receipts are
#' in \code{diagnostics(result)$parallel}; tuning receipts are in
#' \code{diagnostics(result)$metadata$parallel}. Receipts report requested,
#' planned, and used workers and the scheduling reason.
#' For HMAMIS, receipts distinguish cache-build, direct-integration,
#' multiplier-candidate, and certification workers. Within a HDEL-managed
#' collection, work uses one thread per fit to avoid nested parallelism.
#' Because worker processes use a one-thread numerical library policy,
#' fits also stay serial when worker BLAS or matrix multiplication is not
#' verified, or when the caller's compiled reduction grouping would change.
#'
#' \code{\link{sampling_diagnostics}} can schedule independent parameters
#' for long MH chains. It inherits the fit's worker setting unless an
#' explicit diagnostic \code{parallel} list is supplied.
#'
#' A standalone \code{psolve()} with \code{method = "MAMIS"} can use native
#' OpenMP threads for independent multiplier solves within a batch. Draw
#' generation, moment evaluation, weighting, adaptation, and terminal checks
#' stay in their original order. The numerical criteria are unchanged.
#' Automatic execution skips small workloads. Custom callbacks and priors,
#' unpenalized multiplier profiles, and environments or dimensions where
#' the serial numerical route cannot be preserved remain serial, even on a
#' larger worker request. \code{mamis_runs()} uses only the independent-fit
#' layer, avoiding nested workers. Inspect
#' \code{diagnostics(fit)$mamis_batch_execution} for the actual thread counts
#' by batch and the scheduling reason. This route does not require
#' \pkg{processx}.
#'
#' For a large standalone structured linear or linear-IV PG fit with an L1
#' multiplier penalty, native threads may evaluate independent coordinates of
#' the fixed-multiplier central-difference gradient. The old gradient verifies
#' the candidate's first nonzero-multiplier gradient bit for bit. A mismatch
#' disables this route for that fit. Small workloads, unsupported moment
#' functions, matrix products or BLAS implementations, and fits inside
#' \code{tune()} retain the serial gradient. The auto policy uses a more
#' conservative size gate than a request for two or more workers. Neither
#' policy changes the inner solver, line search, or numerical criteria.
#' Inspect \code{diagnostics(fit)$pg_linear_gradient_execution} for the
#' requested and actual workers, preflight result, and reason.
#'
#' For HMAMIS, the worker setting applies to independent prior density
#' cache construction and eligible direct integrations. Repeated direct
#' integrals at the same point can reuse their certified bounds. Neither
#' optimization changes the numerical budgets, proposal or weights.
#' Moment callbacks and multiplier checks are evaluated in
#' draw order, and adaptation proceeds one batch at a time. A rejected native
#' multiplier candidate is repaired by the interior-point solver and
#' independently verified again. The native profile receipt for batch \code{i}
#' is available at
#' \code{diagnostics(fit)$stage_receipts[[i]]$profile$parallel}, and the
#' final-density receipt is at \code{diagnostics(fit)$final_receipt$parallel};
#' \code{direct_workers_used} reports the maximum number of workers that
#' participated in direct integration during the fit.
#'
#' For the compact HMAMIS proposal, \code{diagnostics(fit)$rhs_execution}
#' reports the worker counts for independent prior integrals in each batch.
#'
#' \code{\link{overid_test}} can use native threads for large Gaussian
#' reference simulations with a supported reference BLAS. The normal
#' draws, row order and test rules do not change. See
#' \code{diagnostics(result)$reference_parallel}.
#'
#' @inherit mh_chains references
#' @examples
#' control <- SolverControl()
#' accurate <- SolverControl(
#'   "accurate",
#'   outer = list(max_iterations = 3000L)
#' )
#' sampling_control <- SolverControl(sampling = list(
#'   mh_thinning = 2L,
#'   mh_proposal_scale = 0.05,
#'   mamis_initial_covariance_scale = 0.5,
#'   mamis_degeneracy_patience = 3L
#' ))
#' serial_control <- SolverControl(parallel = list(workers = 1L))
#' @export
SolverControl <- function(accuracy = c("balanced", "accurate"),
                          inner = list(), outer = list(), sampling = list(),
                          hmamis = NULL, parallel = list()) {
  accuracy <- match.arg(accuracy)
  .assert_named_list(inner, "inner")
  .assert_named_list(outer, "outer")
  .assert_named_list(sampling, "sampling")

  preset <- .solver_control_preset(accuracy)
  inner_values <- .merge_control_block(preset$inner, inner, "inner")
  outer_values <- .merge_control_block(preset$outer, outer, "outer")
  sampling_values <- .merge_control_block(preset$sampling, sampling, "sampling")
  .validate_solver_control(inner_values, outer_values, sampling_values)
  execution <- .validate_parallel_control(parallel)

  fields <- list(accuracy = accuracy, inner = inner_values, outer = outer_values,
                 sampling = sampling_values)
  type <- "SolverControl"
  if (length(parallel)) {
    type <- "SolverControlParallel"
    fields$parallel <- execution
  }
  if (!is.null(hmamis)) {
    type <- if (length(parallel)) "SolverControlHMAMISParallel" else "SolverControlHMAMIS"
    fields$hmamis <- .validate_hmamis_control(hmamis)
  }
  do.call(methods::new, c(list(type), fields))
}

#' @rdname SolverControl
#' @exportClass SolverControl
setClass(
  "SolverControl",
  slots = list(
    accuracy = "character",
    inner = "list",
    outer = "list",
    sampling = "list"
  ),
  prototype = list(
    accuracy = "balanced",
    inner = list(),
    outer = list(),
    sampling = list()
  )
)

setValidity("SolverControl", function(object) {
  if (length(object@accuracy) != 1L ||
      !object@accuracy %in% c("balanced", "accurate")) {
    return("accuracy must be either 'balanced' or 'accurate'.")
  }
  tryCatch({
    .validate_solver_control(object@inner, object@outer, object@sampling)
    TRUE
  }, error = function(e) conditionMessage(e))
})

setClass(
  "SolverControlHMAMIS", contains = "SolverControl",
  slots = c(hmamis = "list"),
  prototype = list(hmamis = list())
)

setValidity("SolverControlHMAMIS", function(object) {
  tryCatch({
    .validate_hmamis_control(object@hmamis)
    TRUE
  }, error = function(e) conditionMessage(e))
})

# Subclasses add overrides without changing serialized base controls.
setClass("SolverControlParallel", contains = "SolverControl",
         slots = c(parallel = "list"), prototype = list(parallel = list()))
setClass("SolverControlHMAMISParallel",
         contains = c("SolverControlHMAMIS", "SolverControlParallel"))

setValidity("SolverControlParallel", function(object) {
  tryCatch({
    .validate_parallel_control(object@parallel)
    TRUE
  }, error = function(e) conditionMessage(e))
})

.validate_parallel_control <- function(value) {
  .assert_named_list(value, "parallel")
  if (anyDuplicated(names(value)) || any(!names(value) %in% "workers")) {
    stop("'parallel' accepts only one 'workers' setting.", call. = FALSE)
  }
  workers <- if (!length(value)) "auto" else value$workers
  if (identical(workers, "auto")) return(list(workers = workers))
  if (!is.numeric(workers) || length(workers) != 1L || !is.finite(workers) ||
      workers < 1 || workers != floor(workers) || workers > .Machine$integer.max) {
    stop("'parallel$workers' must be 'auto' or a positive whole number.", call. = FALSE)
  }
  list(workers = as.integer(workers))
}

.parallel_control <- function(control) {
  .validate_parallel_control(
    if (is(control, "SolverControlParallel")) control@parallel else list())
}

.validate_hmamis_control <- function(value) {
  .assert_named_list(value, "hmamis")
  if (anyDuplicated(names(value))) {
    stop("HMAMIS controls must have distinct names.", call. = FALSE)
  }
  # Older controls stored the former default, even when the caller omitted it.
  if ("hard_pilot" %in% names(value)) {
    if (!identical(value$hard_pilot, "fixed_j")) {
      stop("'hmamis$hard_pilot' is no longer supported; omit it to use the default hard pilot.",
           call. = FALSE)
    }
    value$hard_pilot <- NULL
  }
  defaults <- list(scheme = "soft", support_threshold = 0.01, batch_sizes = NULL)
  options <- .merge_control_block(defaults, value, "hmamis")
  if (!is.character(options$scheme) || length(options$scheme) != 1L ||
      !options$scheme %in% c("soft", "hard")) {
    stop("'hmamis$scheme' must be 'soft' or 'hard'.", call. = FALSE)
  }
  threshold <- options$support_threshold
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold < 0) {
    stop("'hmamis$support_threshold' must be a finite, non-negative number.",
         call. = FALSE)
  }
  if (!is.null(options$batch_sizes)) {
    options$batch_sizes <- .validate_hmamis_batches(options$batch_sizes)
  }
  options
}

.validate_hmamis_batches <- function(sizes) {
  if (!is.numeric(sizes) || !length(sizes) || any(!is.finite(sizes)) ||
      any(sizes < 1) || any(sizes != floor(sizes)) ||
      sum(sizes) > .Machine$integer.max) {
    stop("HMAMIS batch sizes must be positive integers with a valid total.",
         call. = FALSE)
  }
  as.integer(sizes)
}

.hmamis_control <- function(control) {
  settings <- .validate_hmamis_control(
    if (is(control, "SolverControlHMAMIS")) control@hmamis else list()
  )
  sampling <- .complete_solver_control(control)$sampling
  if (!is.null(sampling$bounds)) {
    stop("'sampling$bounds' is not supported by HMAMIS; omit it to use the RHS prior's support.",
         call. = FALSE)
  }
  if (is.null(settings$batch_sizes)) {
    .validate_batch_total(sampling$mamis_iterations, sampling$initial_batch_size,
                          sampling$batch_increment, "HMAMIS")
    sizes <- sampling$initial_batch_size +
      (seq_len(sampling$mamis_iterations) - 1) * sampling$batch_increment
    settings$batch_sizes <- .validate_hmamis_batches(sizes)
  }
  settings$parallel <- .parallel_control(control)
  settings
}

.validate_batch_total <- function(rounds, first, increment, method) {
  total <- rounds * (as.double(first) + (rounds - 1) * increment / 2)
  if (total > .Machine$integer.max) {
    stop(method, " total batch size exceeds R's integer range.", call. = FALSE)
  }
}

setMethod("show", "SolverControl", function(object) {
  cat("HDEL Solver Control\n",
      "--------------------\n", sep = "")
  cat("accuracy       :", object@accuracy, "\n")
  cat("inner controls:", length(object@inner), "\n")
  cat("outer controls:", length(object@outer), "\n")
  cat("sampling controls:", length(object@sampling), "\n")
  cat("parallel workers:", .parallel_control(object)$workers, "\n")
})

.solver_control_preset <- function(accuracy) {
  balanced <- list(
    inner = list(
      target_gap = 1e-4,
      max_newton_iterations = 400L,
      max_line_search_iterations = 100L,
      line_search_alpha = 0.01,
      line_search_beta = 0.5,
      lambda_threshold = 1e-6,
      kkt_abs_tolerance = 1e-4,
      kkt_rel_tolerance = 1e-3,
      scad_majorization_max_iterations = 50L,
      scad_majorization_max_total_inner_iterations = 5000L,
      scad_majorization_parameter_tolerance = 1e-6,
      scad_majorization_objective_tolerance = 1e-8,
      preconditioner = "identity",
      fallback = TRUE,
      boundedness_check = TRUE,
      boundedness_max_iterations = 500L,
      boundedness_tolerance = 1e-8,
      scale_floor = 1e-12
    ),
    outer = list(
      max_iterations = 500L,
      max_inner_evaluations = 1000L,
      parameter_tolerance = 1e-6,
      objective_tolerance = 1e-8,
      stationarity_abs_tolerance = 1e-4,
      stationarity_rel_tolerance = 1e-3,
      approximate_stationarity_factor = 50,
      zero_tolerance = 1e-6,
      initial_step = 1e-3,
      minimum_step = 1e-12,
      backtrack_factor = 0.5,
      sufficient_decrease = 1e-4,
      max_backtracks = 30L,
      finite_difference_relative = 1e-5,
      trace_interval = 10L,
      step_initialization = "reset",
      step_growth_interval = 5L,
      safeguard_refresh_interval = 50L,
      safeguard_improvement_tolerance = 1e-3,
      correction_metric = "identity",
      accelerator = "none",
      accelerator_iterations = 100L,
      accelerator_learning_rate = 0.005,
      accelerator_clip = 2,
      accelerator_epsilon = 1e-8,
      accelerator_beta1 = 0.9,
      accelerator_beta2 = 0.995,
      learning_rate = 0.01,
      adam_epsilon = 1e-6,
      beta1 = 0.9,
      beta2 = 0.999
    ),
    sampling = list(
      mh_iterations = 2000L,
      burn_in = "auto",
      mh_thinning = 1L,
      mh_proposal_scale = "auto",
      target_acceptance = 0.234,
      adaptation_exponent = 0.6,
      mamis_iterations = 13L,
      initial_batch_size = 50L,
      batch_increment = 20L,
      degrees_of_freedom = 3,
      mamis_initial_covariance_scale = 1,
      covariance_regularization = 0.01,
      mamis_stage_minimum_ess_fraction = 0.01,
      mamis_degeneracy_patience = 3L,
      mamis_degeneracy_action = "warn",
      mamis_covariance_condition_limit = 1e10,
      parameter_norm = "inf",
      parameter_bound = Inf,
      bounds = NULL,
      acceptance_rate_range = c(0.05, 0.80),
      minimum_ess_fraction = 0.05,
      maximum_inner_failure_fraction = 0.10
    )
  )
  if (identical(accuracy, "balanced")) {
    return(balanced)
  }

  accurate <- balanced
  accurate$inner$max_newton_iterations <- 1000L
  accurate$inner$scad_majorization_max_iterations <- 100L
  accurate$inner$scad_majorization_max_total_inner_iterations <- 20000L
  accurate$inner$boundedness_max_iterations <- 1000L
  accurate$outer$max_iterations <- 4000L
  accurate$outer$max_inner_evaluations <- 10000L
  accurate$outer$accelerator_iterations <- 200L
  accurate$sampling$mh_iterations <- 5000L
  accurate
}

.assert_named_list <- function(x, label) {
  if (!is.list(x)) {
    stop("'", label, "' must be a named list.", call. = FALSE)
  }
  if (length(x) && (is.null(names(x)) || anyNA(names(x)) ||
                    any(!nzchar(names(x))))) {
    stop("Every '", label, "' override must be named.", call. = FALSE)
  }
  if (anyDuplicated(names(x))) {
    stop("'", label, "' overrides must have distinct names.", call. = FALSE)
  }
}

.is_integer_value <- function(x, lower = 1L, upper = .Machine$integer.max) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) && all(is.finite(x)) &&
    all(x >= lower & x <= upper & x == floor(x))
}

.validate_count <- function(x, label, lower = 1L) {
  if (length(x) != 1L || !.is_integer_value(x, lower)) {
    stop("'", label, "' must be a ",
         if (lower == 0L) "non-negative" else "positive",
         " integer within R's integer range.", call. = FALSE)
  }
  as.integer(x)
}

.validate_sampling_bounds <- function(value, dimension = NULL) {
  if (is.null(value)) return(NULL)
  if (is.numeric(value) && !is.complex(value) && is.null(dim(value)) &&
      length(value) == 2L) {
    value <- matrix(value, nrow = 1L)
  }
  if (!is.matrix(value) || !is.numeric(value) || is.complex(value) ||
      ncol(value) != 2L || !nrow(value) || anyNA(value) ||
      any(value[, 1L] >= value[, 2L])) {
    stop(
      "sampling$bounds must be NULL, c(lower, upper), or a ",
      "two-column numeric matrix with lower < upper in each row.",
      call. = FALSE
    )
  }
  if (!is.null(dimension) && !nrow(value) %in% c(1L, dimension)) {
    stop("sampling$bounds must give one interval or one row per parameter.",
         call. = FALSE)
  }
  storage.mode(value) <- "double"
  colnames(value) <- c("lower", "upper")
  value
}

.check_bounds_conflict <- function(bounds, norm, bound) {
  if (!is.null(bounds) && (is.finite(bound) || norm != "inf")) {
    stop("Use sampling$bounds or the legacy norm and bound, not both.",
         call. = FALSE)
  }
}

.check_dots <- function(expression, caller, allowed = character()) {
  extra <- as.list(expression)[-1L]
  if (!length(extra)) return(invisible(FALSE))
  keys <- names(extra) %||% rep("", length(extra))
  if (anyNA(keys) || any(!nzchar(keys))) {
    stop("[", caller, "] Unexpected unnamed argument.", call. = FALSE)
  }
  unknown <- setdiff(keys, allowed)
  if (length(unknown)) {
    stop("[", caller, "] Unsupported argument(s): ",
         paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  if (anyDuplicated(keys)) {
    stop("[", caller, "] Additional argument names must be distinct.",
         call. = FALSE)
  }
  invisible(TRUE)
}

.merge_control_block <- function(defaults, overrides, label) {
  unknown <- setdiff(names(overrides), names(defaults))
  if (length(unknown)) {
    stop(
      "Unknown ", label, " control(s): ", paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }
  utils::modifyList(defaults, overrides, keep.null = TRUE)
}

.validate_solver_control <- function(inner, outer, sampling) {
  positive <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop("Control '", name, "' must be a positive finite number.", call. = FALSE)
    }
  }
  nonnegative <- function(x, name) {
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 0) {
      stop("Control '", name, "' must be a non-negative finite number.", call. = FALSE)
    }
  }

  lapply(c("target_gap", "line_search_alpha", "line_search_beta",
           "lambda_threshold", "kkt_abs_tolerance", "kkt_rel_tolerance",
           "boundedness_tolerance", "scale_floor"),
         function(name) positive(inner[[name]], paste0("inner$", name)))
  lapply(c("max_newton_iterations", "max_line_search_iterations",
           "boundedness_max_iterations",
           "scad_majorization_max_iterations",
           "scad_majorization_max_total_inner_iterations"),
         function(name) .validate_count(inner[[name]], paste0("inner$", name)))
  lapply(c("scad_majorization_parameter_tolerance",
           "scad_majorization_objective_tolerance"),
         function(name) nonnegative(inner[[name]], paste0("inner$", name)))
  if (length(inner$preconditioner) != 1L ||
      !inner$preconditioner %in% c("identity", "diag")) {
    stop("inner$preconditioner must be 'identity' or 'diag'.", call. = FALSE)
  }
  if (!is.logical(inner$fallback) || length(inner$fallback) != 1L ||
      is.na(inner$fallback) || !is.logical(inner$boundedness_check) ||
      length(inner$boundedness_check) != 1L || is.na(inner$boundedness_check)) {
    stop("Inner fallback controls must be single non-missing logical values.",
         call. = FALSE)
  }

  lapply(c("max_iterations", "max_inner_evaluations", "max_backtracks",
           "trace_interval", "step_growth_interval",
           "safeguard_refresh_interval", "accelerator_iterations"),
         function(name) .validate_count(outer[[name]], paste0("outer$", name)))
  lapply(c("initial_step", "minimum_step", "backtrack_factor",
           "finite_difference_relative", "approximate_stationarity_factor",
           "accelerator_learning_rate",
           "accelerator_clip", "accelerator_epsilon",
           "learning_rate", "adam_epsilon"),
         function(name) positive(outer[[name]], paste0("outer$", name)))
  lapply(c("parameter_tolerance", "objective_tolerance",
           "stationarity_abs_tolerance", "stationarity_rel_tolerance",
           "zero_tolerance", "sufficient_decrease",
           "safeguard_improvement_tolerance", "beta1", "beta2",
           "accelerator_beta1", "accelerator_beta2"),
         function(name) nonnegative(outer[[name]], paste0("outer$", name)))
  if (outer$minimum_step > outer$initial_step) {
    stop("outer$minimum_step cannot exceed outer$initial_step.", call. = FALSE)
  }
  if (outer$backtrack_factor >= 1 || outer$sufficient_decrease >= 1) {
    stop("Backtracking factors must be smaller than one.", call. = FALSE)
  }
  if (inner$line_search_alpha >= 1 || inner$line_search_beta >= 1) {
    stop("Inner line-search factors must be smaller than one.", call. = FALSE)
  }
  if (outer$beta1 >= 1 || outer$beta2 >= 1 || outer$beta1 < 0 || outer$beta2 < 0) {
    stop("outer$beta1 and outer$beta2 must lie in [0, 1).", call. = FALSE)
  }
  if (length(outer$accelerator) != 1L ||
      !outer$accelerator %in% c("none", "bounded_normalized")) {
    stop("outer$accelerator must be 'none' or 'bounded_normalized'.",
         call. = FALSE)
  }
  if (length(outer$step_initialization) != 1L ||
      !outer$step_initialization %in% c(
        "reset", "previous", "controlled", "safeguarded"
      )) {
    stop(
      "outer$step_initialization must be 'reset', 'previous', ",
      "'controlled', or 'safeguarded'.",
         call. = FALSE)
  }
  if (outer$safeguard_improvement_tolerance >= 1) {
    stop(
      "outer$safeguard_improvement_tolerance must be smaller than one.",
      call. = FALSE
    )
  }
  if (length(outer$correction_metric) != 1L ||
      !outer$correction_metric %in% c("identity", "frozen_accelerator")) {
    stop(
      "outer$correction_metric must be 'identity' or ",
      "'frozen_accelerator'.", call. = FALSE
    )
  }
  if (identical(outer$correction_metric, "frozen_accelerator") &&
      !identical(outer$accelerator, "bounded_normalized")) {
    stop(
      "outer$correction_metric = 'frozen_accelerator' requires ",
      "outer$accelerator = 'bounded_normalized'.", call. = FALSE
    )
  }
  if (outer$accelerator_clip < 1) {
    stop("outer$accelerator_clip must be at least one.", call. = FALSE)
  }
  if (outer$accelerator_beta1 < 0 || outer$accelerator_beta1 >= 1 ||
      outer$accelerator_beta2 < 0 || outer$accelerator_beta2 >= 1) {
    stop("outer accelerator beta values must lie in [0, 1).", call. = FALSE)
  }
  if (!identical(outer$accelerator, "none") &&
      outer$accelerator_iterations + 1 >= outer$max_inner_evaluations) {
    stop(
      "outer$max_inner_evaluations must leave work for deterministic ",
      "stationarity correction after the accelerator.", call. = FALSE
    )
  }

  lapply(c("mh_iterations", "mh_thinning", "mamis_iterations",
           "initial_batch_size", "batch_increment", "mamis_degeneracy_patience"),
         function(name) .validate_count(sampling[[name]], paste0("sampling$", name)))
  lapply(c("target_acceptance", "adaptation_exponent",
           "degrees_of_freedom", "mamis_initial_covariance_scale",
           "covariance_regularization",
           "mamis_covariance_condition_limit"),
         function(name) positive(sampling[[name]], paste0("sampling$", name)))
  if (!identical(sampling$mh_proposal_scale, "auto")) {
    positive(sampling$mh_proposal_scale, "sampling$mh_proposal_scale")
  }
  if (length(sampling$mamis_degeneracy_action) != 1L ||
      !sampling$mamis_degeneracy_action %in% c("warn", "stop")) {
    stop(
      "sampling$mamis_degeneracy_action must be 'warn' or 'stop'.",
      call. = FALSE
    )
  }
  if (sampling$mamis_covariance_condition_limit <= 1) {
    stop(
      "sampling$mamis_covariance_condition_limit must exceed one.",
      call. = FALSE
    )
  }
  if (!identical(sampling$burn_in, "auto")) {
    .validate_count(sampling$burn_in, "sampling$burn_in", lower = 0L)
  }
  if (length(sampling$parameter_norm) != 1L ||
      !sampling$parameter_norm %in% c("inf", "l1", "l2")) {
    stop("sampling$parameter_norm must be 'inf', 'l1', or 'l2'.",
         call. = FALSE)
  }
  bound <- sampling$parameter_bound
  if (!is.numeric(bound) || is.complex(bound) || length(bound) != 1L ||
      is.na(bound) || bound <= 0) {
    stop("sampling$parameter_bound must be positive or Inf.", call. = FALSE)
  }
  .check_bounds_conflict(.validate_sampling_bounds(sampling$bounds),
                         sampling$parameter_norm, bound)
  range <- sampling$acceptance_rate_range
  if (!is.numeric(range) || length(range) != 2L || anyNA(range) ||
      any(!is.finite(range)) || range[1L] < 0 || range[2L] > 1 ||
      range[1L] >= range[2L]) {
    stop(
      "sampling$acceptance_rate_range must satisfy 0 <= lower < upper <= 1.",
      call. = FALSE
    )
  }
  lapply(c("minimum_ess_fraction", "maximum_inner_failure_fraction",
           "mamis_stage_minimum_ess_fraction"),
         function(name) {
           value <- sampling[[name]]
           if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
               value < 0 || value > 1) {
             stop("Control 'sampling$", name,
                  "' must lie in [0, 1].", call. = FALSE)
           }
         })
  if (sampling$target_acceptance >= 1 || sampling$adaptation_exponent > 1) {
    stop("Sampling rates must lie in (0, 1].", call. = FALSE)
  }
  if (sampling$degrees_of_freedom <= 2) {
    stop(
      "sampling$degrees_of_freedom must exceed two so that the configured ",
      "MAMIS Student proposal has a finite covariance.", call. = FALSE
    )
  }
  if (!identical(sampling$burn_in, "auto") &&
      sampling$burn_in >= sampling$mh_iterations) {
    stop("sampling$burn_in must be smaller than sampling$mh_iterations.",
         call. = FALSE)
  }
  resolved_burn_in <- if (identical(sampling$burn_in, "auto")) {
    floor(sampling$mh_iterations / 2)
  } else {
    sampling$burn_in
  }
  if (sampling$mh_thinning > sampling$mh_iterations - resolved_burn_in) {
    stop(
      "sampling$mh_thinning must leave at least one retained MH draw after burn-in.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.as_legacy_solver_options <- function(control, overrides = list()) {
  if (!is(control, "SolverControl")) {
    stop("'control' must be a SolverControl object.", call. = FALSE)
  }
  .assert_named_list(overrides, "solveropt")
  blocks <- .complete_solver_control(control)
  inner <- blocks$inner
  outer <- blocks$outer
  sampling <- blocks$sampling
  automatic_burn_in <- identical(sampling$burn_in, "auto")
  mapped <- list(
    target_gap = inner$target_gap,
    MAX_NT_ITER = as.integer(inner$max_newton_iterations),
    MAX_LS_ITER = as.integer(inner$max_line_search_iterations),
    ALPHA = inner$line_search_alpha,
    BETA = inner$line_search_beta,
    lam_thresh = inner$lambda_threshold,
    preconmat = inner$preconditioner,
    ipm_fallback = inner$fallback,
    ipm_boundedness_check = inner$boundedness_check,
    ipm_boundedness_max_iter = as.integer(inner$boundedness_max_iterations),
    ipm_boundedness_tol = inner$boundedness_tolerance,
    ipm_scale_floor = inner$scale_floor,
    max_iter = as.integer(outer$max_iterations),
    pg_max_inner_calls = as.integer(outer$max_inner_evaluations),
    tolerance = outer$parameter_tolerance,
    learning_rate = outer$learning_rate,
    eps_adam = outer$adam_epsilon,
    mom_beta1 = outer$beta1,
    mom_beta2 = outer$beta2,
    pg_initial_step = outer$initial_step,
    pg_min_step = outer$minimum_step,
    pg_backtrack = outer$backtrack_factor,
    pg_sufficient_decrease = outer$sufficient_decrease,
    pg_max_backtrack = as.integer(outer$max_backtracks),
    pg_fd_relative = outer$finite_difference_relative,
    pg_trace_interval = as.integer(outer$trace_interval),
    pg_step_initialization = outer$step_initialization,
    pg_step_growth_interval = as.integer(outer$step_growth_interval),
    pg_safeguard_refresh_interval =
      as.integer(outer$safeguard_refresh_interval),
    pg_safeguard_improvement_tol =
      outer$safeguard_improvement_tolerance,
    pg_correction_metric = outer$correction_metric,
    pg_accelerator = outer$accelerator,
    pg_accelerator_max_iter = as.integer(outer$accelerator_iterations),
    pg_accelerator_learning_rate = outer$accelerator_learning_rate,
    pg_accelerator_clip = outer$accelerator_clip,
    pg_accelerator_epsilon = outer$accelerator_epsilon,
    pg_accelerator_beta1 = outer$accelerator_beta1,
    pg_accelerator_beta2 = outer$accelerator_beta2,
    pg_param_tol = outer$parameter_tolerance,
    pg_objective_tol = outer$objective_tolerance,
    pg_stationarity_abs_tol = outer$stationarity_abs_tolerance,
    pg_stationarity_rel_tol = outer$stationarity_rel_tolerance,
    pg_inner_kkt_abs_tol = inner$kkt_abs_tolerance,
    pg_inner_kkt_rel_tol = inner$kkt_rel_tolerance,
    pg_zero_tol = outer$zero_tolerance,
    scad_lla_max_iter = as.integer(
      inner$scad_majorization_max_iterations
    ),
    scad_lla_max_total_inner_iter = as.integer(
      inner$scad_majorization_max_total_inner_iterations
    ),
    scad_lla_param_tol = inner$scad_majorization_parameter_tolerance,
    scad_lla_objective_tol = inner$scad_majorization_objective_tolerance,
    iter_sl = as.integer(sampling$mh_iterations),
    burn_in = if (automatic_burn_in) 0L else as.integer(sampling$burn_in),
    burn_in_auto = automatic_burn_in,
    mh_thinning = as.integer(sampling$mh_thinning),
    mh_proposal_scale = if (identical(sampling$mh_proposal_scale, "auto")) {
      0
    } else {
      sampling$mh_proposal_scale
    },
    target_acc = sampling$target_acceptance,
    kappa = sampling$adaptation_exponent,
    K_iter = as.integer(sampling$mamis_iterations),
    nk0 = as.integer(sampling$initial_batch_size),
    nk_step = as.integer(sampling$batch_increment),
    df = sampling$degrees_of_freedom,
    mamis_initial_covariance_scale =
      sampling$mamis_initial_covariance_scale,
    eps_cov = sampling$covariance_regularization,
    mamis_stage_minimum_ess_fraction =
      sampling$mamis_stage_minimum_ess_fraction,
    mamis_degeneracy_patience =
      as.integer(sampling$mamis_degeneracy_patience),
    mamis_degeneracy_action = sampling$mamis_degeneracy_action,
    mamis_covariance_condition_limit =
      sampling$mamis_covariance_condition_limit,
    beta_norm = sampling$parameter_norm,
    beta_bound = sampling$parameter_bound
  )
  resolved <- utils::modifyList(mapped, overrides, keep.null = TRUE)
  if ("burn_in" %in% names(overrides) &&
      !"burn_in_auto" %in% names(overrides)) {
    resolved$burn_in_auto <- FALSE
  }
  if (length(overrides)) validate_solver_options_cpp(resolved)
  bounds <- .validate_sampling_bounds(sampling$bounds)
  .check_bounds_conflict(bounds, resolved$beta_norm, resolved$beta_bound)
  attr(resolved, "hdel_sampling_bounds") <- bounds
  resolved
}

.complete_solver_control <- function(control) {
  accuracy <- if (length(control@accuracy) == 1L &&
                  control@accuracy %in% c("balanced", "accurate")) {
    control@accuracy
  } else {
    "balanced"
  }
  preset <- .solver_control_preset(accuracy)
  list(
    accuracy = accuracy,
    inner = .merge_control_block(preset$inner, control@inner, "inner"),
    outer = .merge_control_block(preset$outer, control@outer, "outer"),
    sampling = .merge_control_block(
      preset$sampling, control@sampling, "sampling"
    ),
    parallel = .parallel_control(control)
  )
}

.control_summary <- function(control) {
  .complete_solver_control(control)
}
