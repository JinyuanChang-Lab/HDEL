#' @rdname sampling-accessors
#' @aliases parameter_draws,ELresult-method
#' @export
setMethod("parameter_draws", "ELresult", function(object, retained = TRUE, ...) {
  if (!object@method %in% c("MH", "MAMIS")) {
    stop("parameter_draws() is available only for MH and MAMIS results.",
         call. = FALSE)
  }
  if (!is.logical(retained) || length(retained) != 1L || is.na(retained)) {
    stop("'retained' must be TRUE or FALSE.", call. = FALSE)
  }
  draws <- object@theta_draws
  if (!isTRUE(retained) || !identical(object@method, "MH") || !ncol(draws)) {
    return(draws)
  }
  columns <- object@diagnostics$retained_columns
  if (!is.null(columns)) {
    columns <- suppressWarnings(as.integer(columns))
    if (!length(columns) || anyNA(columns) || any(columns < 1L) ||
        any(columns > ncol(draws)) || anyDuplicated(columns) ||
        is.unsorted(columns, strictly = TRUE)) {
      stop("The MH result does not contain valid retained-chain columns.",
           call. = FALSE)
    }
    return(draws[, columns, drop = FALSE])
  }
  start <- suppressWarnings(as.integer(
    object@diagnostics$retained_start_column %||% 1L
  ))
  if (!length(start) || is.na(start) || start < 1L || start > ncol(draws)) {
    stop("The MH result does not contain a valid retained-chain boundary.",
         call. = FALSE)
  }
  draws[, seq.int(start, ncol(draws)), drop = FALSE]
})

#' @rdname sampling-accessors
#' @aliases parameter_draws,ELresultHMAMIS-method
#' @export
setMethod("parameter_draws", "ELresultHMAMIS", function(object, retained = TRUE, ...) {
  if (!is.logical(retained) || length(retained) != 1L || is.na(retained)) {
    stop("'retained' must be TRUE or FALSE.", call. = FALSE)
  }
  if (length(list(...))) {
    stop("HMAMIS draws do not take additional arguments.", call. = FALSE)
  }
  object@theta_draws
})

#' @rdname sampling-accessors
#' @aliases acceptance_rate,ELresultMH-method
#' @export
setMethod("acceptance_rate", "ELresultMH", function(
    object, phase = c("sampling", "warmup", "overall"), ...) {
  phase <- match.arg(phase)
  field <- switch(
    phase,
    sampling = "sampling_acceptance_ratio",
    warmup = "warmup_acceptance_ratio",
    overall = "acceptance_ratio"
  )
  value <- object@diagnostics[[field]]
  if (is.null(value) && identical(phase, "overall")) value <- object@accept_rio
  as.numeric(value)[1L]
})

#' @rdname sampling-accessors
#' @aliases importance_weights,ELresultMAMIS-method
#' @export
setMethod("importance_weights", "ELresultMAMIS", function(
    object, normalize = TRUE, log = FALSE, ...) {
  if (!is.logical(normalize) || length(normalize) != 1L || is.na(normalize)) {
    stop("'normalize' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(log) || length(log) != 1L || is.na(log)) {
    stop("'log' must be TRUE or FALSE.", call. = FALSE)
  }
  weights <- as.numeric(object@weights)
  log_weights <- as.numeric(object@log_weights)
  if (!length(log_weights) && length(weights)) {
    log_weights <- rep(-Inf, length(weights))
    positive <- is.finite(weights) & weights > 0
    log_weights[positive] <- log(weights[positive]) +
      (object@diagnostics$log_weight_shift %||% 0)
  }
  if (length(log_weights) && length(log_weights) != length(weights)) {
    stop("The MAMIS log weights do not match the draw count.", call. = FALSE)
  }
  valid_log <- length(log_weights) > 0L &&
    !anyNA(log_weights) && !any(is.nan(log_weights)) &&
    !any(log_weights == Inf)
  if (isTRUE(log) && !isTRUE(normalize)) {
    if (!valid_log) {
      stop("The MAMIS result does not contain valid log weights.",
           call. = FALSE)
    }
    return(log_weights)
  }
  if (isTRUE(normalize) && valid_log) {
    finite <- is.finite(log_weights)
    if (!any(finite)) {
      stop("The MAMIS weights cannot be normalized.", call. = FALSE)
    }
    shift <- max(log_weights[finite])
    log_total <- shift + log(sum(exp(log_weights[finite] - shift)))
    normalized_log_weights <- log_weights - log_total
    if (isTRUE(log)) return(normalized_log_weights)
    return(exp(normalized_log_weights))
  }
  if (!isTRUE(normalize)) return(weights)
  total <- sum(weights)
  if (!length(weights) || any(!is.finite(weights)) || any(weights < 0) ||
      !is.finite(total) || total <= 0) {
    stop("The MAMIS weights cannot be normalized.", call. = FALSE)
  }
  weights / total
})

#' @rdname sampling-accessors
#' @aliases effective_sample_size,ELresultMAMIS-method
#' @export
setMethod("effective_sample_size", "ELresultMAMIS", function(object, ...) {
  weights <- importance_weights(object, normalize = TRUE)
  1 / sum(weights^2)
})

#' @rdname sampling-accessors
#' @aliases importance_weights,ELresultHMAMIS-method
#' @param type For HMAMIS, ordinary (\code{"ordinary"}) or Equation (4)
#'   (\code{"eq4"}) importance weights.
#' @export
setMethod("importance_weights", "ELresultHMAMIS", function(
    object, normalize = TRUE, log = FALSE,
    ..., type = c("ordinary", "eq4")) {
  type <- match.arg(type)
  if (!is.logical(normalize) || length(normalize) != 1L || is.na(normalize)) {
    stop("'normalize' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(log) || length(log) != 1L || is.na(log)) {
    stop("'log' must be TRUE or FALSE.", call. = FALSE)
  }
  if (length(list(...))) {
    stop("HMAMIS importance weights do not take additional arguments.",
         call. = FALSE)
  }
  if (!isTRUE(object@diagnostics$certified)) {
    stop("The HMAMIS fit did not produce certified importance weights.",
         call. = FALSE)
  }
  log_weights <- if (identical(type, "ordinary")) {
    object@ordinary_log_weights
  } else {
    object@eq4_log_weights
  }
  if (!normalize && log) return(log_weights)
  shifted <- log_weights - max(log_weights)
  if (!normalize) return(exp(shifted))
  normalized <- shifted - log(sum(exp(shifted)))
  if (log) normalized else exp(normalized)
})

#' @rdname proposal_history
#' @aliases proposal_history,ELresultHMAMIS-method
#' @export
setMethod("proposal_history", "ELresultHMAMIS", function(object, ...) {
  object@diagnostics$proposal_history
})

#' @rdname proposal_history
#' @aliases proposal_history,ELresultMH-method
#' @export
setMethod("proposal_history", "ELresultMH", function(object, ...) {
  d <- object@diagnostics
  scale <- as.numeric(d$proposal_scale_history %||% numeric(0))
  accepted <- as.logical(d$accepted_history %||% logical(0))
  if (!length(scale) || length(accepted) != length(scale) ||
      any(!is.finite(scale)) || any(scale <= 0)) {
    stop("The MH result does not contain a valid proposal history.",
         call. = FALSE)
  }
  warmup <- suppressWarnings(as.integer(d$warmup_iterations %||% 0L))
  if (length(warmup) != 1L || is.na(warmup) || warmup < 0L ||
      warmup > length(scale)) {
    stop("The MH result does not contain a valid warm-up boundary.",
         call. = FALSE)
  }
  iteration <- seq_along(scale)
  data.frame(
    iteration = iteration,
    phase = ifelse(iteration <= warmup, "warmup", "sampling"),
    proposal_scale = scale,
    accepted = accepted,
    stringsAsFactors = FALSE
  )
})

.sampling_initial_values <- function(object, count, initial_values,
                                     unit = c("chain", "run")) {
  unit <- match.arg(unit)
  dimension <- length(object@theta0)
  labels <- names(object@theta0)
  if (is.null(labels) || length(labels) != dimension || any(!nzchar(labels))) {
    labels <- paste0("theta", seq_len(dimension))
  }
  formula <- .is_formula_moment(object@moment)
  order_start <- function(value) if (formula) .order_named_theta(value, labels) else value
  values <- if (is.null(initial_values)) {
    matrix(object@theta0, nrow = dimension, ncol = count)
  } else if (is.numeric(initial_values) && is.null(dim(initial_values))) {
    if (length(initial_values) != dimension) {
      stop("A numeric 'initial_values' vector must match length(theta0).",
           call. = FALSE)
    }
    matrix(order_start(initial_values), nrow = dimension, ncol = count)
  } else if (is.matrix(initial_values)) {
    if (!is.numeric(initial_values) ||
        !identical(dim(initial_values), c(dimension, count))) {
      stop(
        "A matrix 'initial_values' must have parameters in rows and ",
        unit, "s in columns.",
        call. = FALSE
      )
    }
    if (formula && .matching_theta_names(rownames(initial_values), labels))
      initial_values[labels, , drop = FALSE] else initial_values
  } else if (is.list(initial_values)) {
    if (length(initial_values) != count ||
        !all(vapply(initial_values, function(value) {
          is.numeric(value) && length(value) == dimension
        }, logical(1)))) {
      stop(
        "A list 'initial_values' must contain one numeric parameter vector per ",
        unit, ".",
        call. = FALSE
      )
    }
    do.call(cbind, lapply(initial_values, order_start))
  } else {
    stop("Unsupported 'initial_values' specification.", call. = FALSE)
  }
  storage.mode(values) <- "double"
  if (any(!is.finite(values))) {
    stop("Every sampling starting value must be finite.", call. = FALSE)
  }
  rownames(values) <- labels
  colnames(values) <- paste0(unit, seq_len(count))
  values
}

.sampling_start_plan <- function(object, count, initial_values, seeds,
                                 unit = c("chain", "run"),
                                 start_strategy = object@start_strategy,
                                 start_control = object@start_control,
                                 solver_control = object@control) {
  unit <- match.arg(unit)
  start_strategy <- .validate_start_strategy(start_strategy)
  start_control <- .resolve_start_control(start_control, object@start_control)
  requested <- .sampling_initial_values(
    object, count, initial_values, unit = unit
  )
  options <- .problem_domain_options(
    .as_legacy_solver_options(solver_control, object@solveropt %||% list()),
    .problem_bound(object)
  )

  if (is.null(initial_values) && identical(start_strategy, "auto")) {
    centre_preparation <- .prepare_problem_start(
      object, requested[, 1L], strategy = start_strategy,
      start_control = start_control, method = object@method,
      solver_control = solver_control,
      seed_source = "problem_default",
      sampling_options = options
    )
    preparations <- replicate(count, centre_preparation, simplify = FALSE)
  } else {
    preparations <- lapply(seq_len(count), function(index) {
      .prepare_problem_start(
        object, requested[, index], strategy = start_strategy,
        start_control = start_control, method = object@method,
        solver_control = solver_control,
        seed_source = "sampling_initial_values",
        sampling_options = options
      )
    })
  }

  # Jitter automatic starts around a shared center, never explicit starts.
  if (is.null(initial_values) && identical(start_strategy, "auto") &&
      count > 1L && start_control$jitter_scale > 0) {
    centre <- preparations[[1L]]$value
    centre_preparation <- preparations[[1L]]
    preparations <- lapply(seq_len(count), function(index) {
      if (index == 1L) return(centre_preparation)
      set.seed(seeds[index])
      perturbation <- stats::rnorm(
        length(centre), sd = start_control$jitter_scale * (1 + abs(centre))
      )
      candidate <- .project_sampling_start(
        centre + perturbation, options
      )
      names(candidate) <- names(centre)
      candidate_summary <- tryCatch(
        .start_moment_summary(
          object, candidate, centre_preparation$diagnostics$moment_indices
        ),
        error = identity
      )
      preparation <- centre_preparation
      if (inherits(candidate_summary, "error")) {
        preparation$diagnostics$status <- "auto_jitter_fallback"
        preparation$diagnostics$jittered <- FALSE
        preparation$diagnostics$jitter_message <-
          conditionMessage(candidate_summary)
        return(preparation)
      }
      preparation$value <- candidate
      preparation$diagnostics$status <- "auto_balanced_jittered"
      preparation$diagnostics$jittered <- TRUE
      preparation$diagnostics$jitter <- candidate - centre
      preparation$diagnostics$balanced_centre <- centre
      preparation$diagnostics$final_criterion <- candidate_summary$criterion
      preparation$diagnostics$final_max_abs_moment_mean <-
        candidate_summary$max_abs_mean
      preparation
    })
  }
  for (index in seq_len(count)) {
    preparations[[index]]$diagnostics$requested <- requested[, index]
    preparations[[index]]$diagnostics$jittered <-
      isTRUE(preparations[[index]]$diagnostics$jittered)
  }
  names(preparations) <- colnames(requested)
  list(requested = requested, preparations = preparations)
}

.sampling_seeds <- function(seeds, count, unit = c("chain", "run")) {
  unit <- match.arg(unit)
  if (is.null(seeds)) {
    return(as.integer(sample.int(.Machine$integer.max, count)))
  }
  if (length(seeds) != count || !.is_integer_value(seeds)) {
    stop("'seeds' must contain one positive integer per ", unit, ".",
         call. = FALSE)
  }
  seeds <- as.integer(seeds)
  if (anyDuplicated(seeds)) {
    stop("Sampling ", unit, " seeds must be distinct.", call. = FALSE)
  }
  seeds
}

.sampling_collection_seeds <- function(seeds, count, unit) {
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  original_rng <- if (had_rng) get(".Random.seed", envir = .GlobalEnv) else NULL
  kind <- unname(RNGkind())
  supplied <- !is.null(seeds)
  resolved <- .sampling_seeds(seeds, count, unit)
  restore_rng <- if (supplied) original_rng else get(".Random.seed", envir = .GlobalEnv)
  # Keep the seed-generation draw only when the caller omitted seeds.
  restore <- function() {
    if (had_rng || !supplied) {
      assign(".Random.seed", restore_rng, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }
  list(seeds = resolved, supplied = supplied, kind = kind, restore = restore)
}

# Capture only the inputs needed by one fit, not the active map or collection.
.sampling_collection_task <- function(object, method, control, starts,
                                      preparations, seeds, rng_kind, verbose) {
  force(object)
  force(method)
  force(control)
  force(starts)
  force(preparations)
  force(seeds)
  force(rng_kind)
  force(verbose)
  caller_pid <- Sys.getpid()
  function(index) {
    # Match the caller's RNG in workers without resetting the serial stream.
    if (Sys.getpid() != caller_pid && !identical(unname(RNGkind()), rng_kind)) {
      suppressWarnings(do.call(RNGkind, as.list(rng_kind)))
    }
    tryCatch(
      psolve(
        object, theta0 = starts[, index], method = method,
        control = control, seed = seeds[index], verbose = verbose,
        .prepared_start = preparations[[index]]
      ),
      error = identity
    )
  }
}

.run_sampling_collection <- function(object, count, initial_values, rng,
                                     unit, method, start_strategy, start_control,
                                     control, verbose) {
  plan <- .sampling_start_plan(
    object, count, initial_values, rng$seeds, unit = unit,
    start_strategy = start_strategy, start_control = start_control,
    solver_control = control
  )
  task <- .sampling_collection_task(
    object, method, control, plan$requested, plan$preparations,
    rng$seeds, rng$kind, verbose
  )
  execution <- .hdel_parallel_map(
    seq_len(count), task, control, object, eligible = !verbose
  )
  list(plan = plan, execution = execution)
}

.sampling_collection_metadata <- function(batch, rng, count, completed, unit,
                                          start_strategy) {
  totals <- stats::setNames(
    list(count, completed, count - completed),
    paste0(c("requested_", "completed_", "failed_"), unit, "s")
  )
  receipt <- batch$execution$receipt
  c(totals, list(
    seeds_supplied = rng$supplied,
    rng_kind = rng$kind,
    start_strategy = start_strategy,
    starts = lapply(batch$plan$preparations, function(preparation) {
      utils::modifyList(preparation$diagnostics, list(actual = preparation$value))
    }),
    execution = if (receipt$used_workers > 1L) "parallel" else "sequential",
    parallel = receipt
  ))
}

#' Run independent MH chains
#'
#' The Metropolis-Hastings sampler for Bayesian penalized empirical
#' likelihood follows Algorithm 1 of Chang, Tang and Zhu (2025).
#'
#' Runs several seeded copies of an MH `ELproblem` and returns one S4
#' collection. Successful chains are retained if another chain raises an
#' R-level error. Numerical computation quality remains separate from
#' multi-chain R-hat and ESS diagnostics.
#' @details Use [SolverControl()] to set a worker limit for eligible
#'   independent chains. Starting values and seeds are assigned in the calling
#'   session, and the transitions within each chain remain sequential.
#'   `diagnostics(result)$parallel` records how the chains were executed.
#'
#' @param object An `ELproblem` with `method = "MH"`.
#' @param chains Number of independent chains. At least two are required.
#' @param initial_values `NULL`, one numeric parameter vector, a
#'   parameter-by-chain numeric matrix, or a list containing one vector per
#'   chain.
#' @param seeds Optional distinct positive integer seeds. When omitted, seeds
#'   are generated from the caller's RNG stream and recorded in the result.
#' @param control Optional `SolverControl`; the problem control is used by
#'   default.
#' @param start_strategy Optional override of the problem's start policy.
#'   `"auto"` prepares a moment-balanced centre and lightly disperses default
#'   multi-chain starts; `"user"` preserves supplied starts exactly.
#' @param start_control Optional named overrides for start preparation.
#' @param verbose Whether to forward backend progress messages.
#' @return An `ELresultMHChains` object.
#' @references
#' Chang, J., Tang, C. Y., & Zhu, Y. (2025). Bayesian penalized empirical
#' likelihood and Markov chain Monte Carlo sampling.
#' \emph{Journal of the Royal Statistical Society Series B: Statistical
#' Methodology}, \strong{87}, 1127--1149.
#' \doi{10.1093/jrsssb/qkaf009}.
#' @examples
#' n <- 20L
#' r <- 10L
#' x <- matrix(rnorm(n * r), n)
#' moment <- Moment(
#'   g = function(theta, x) sweep(x, 2L, rep(theta, length.out = ncol(x)), "-"),
#'   x = x
#' )
#' problem <- ELproblem(moment, theta0 = c(0, 0), method = "MH", tuning = 0.2)
#' chains <- mh_chains(
#'   problem, chains = 2L,
#'   control = SolverControl(sampling = list(
#'     mh_iterations = 20L, burn_in = 10L
#'   ))
#' )
#' sampling_diagnostics(chains, minimum_ess = 1)
#' @export
mh_chains <- function(object, chains = 4L, initial_values = NULL,
                      seeds = NULL, control = NULL, start_strategy = NULL,
                      start_control = NULL, verbose = FALSE) {
  if (!is(object, "ELproblem")) {
    stop("'object' must be an ELproblem.", call. = FALSE)
  }
  if (!identical(object@method, "MH")) {
    stop("mh_chains() requires an ELproblem with method = 'MH'.",
         call. = FALSE)
  }
  if (length(chains) != 1L || !.is_integer_value(chains, lower = 2L)) {
    stop("'chains' must be an integer of at least two.", call. = FALSE)
  }
  chains <- as.integer(chains)
  if (is.null(control)) control <- object@control
  if (!is(control, "SolverControl")) {
    stop("'control' must be a SolverControl object.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(start_strategy)) start_strategy <- object@start_strategy
  start_strategy <- .validate_start_strategy(start_strategy)
  if (is.null(start_control)) {
    start_control <- object@start_control
  } else {
    start_control <- .resolve_start_control(start_control, object@start_control)
  }

  rng <- .sampling_collection_seeds(seeds, chains, "chain")
  on.exit(rng$restore(), add = TRUE)
  batch <- .run_sampling_collection(
    object, chains, initial_values, rng, "chain", "MH",
    start_strategy, start_control, control, verbose
  )
  starts <- batch$plan$requested
  execution <- batch$execution
  fits <- vector("list", chains)
  names(fits) <- colnames(starts)
  records <- data.frame(
    chain = seq_len(chains),
    seed = rng$seeds,
    status = rep("R_error", chains),
    quality = rep("sampling-failed", chains),
    usable = rep(FALSE, chains),
    error = rep("not run", chains),
    stringsAsFactors = FALSE
  )
  for (chain in seq_len(chains)) {
    value <- execution$values[[chain]]
    if (inherits(value, "error")) {
      records$error[chain] <- conditionMessage(value)
      next
    }
    report <- diagnose(value)
    fits[[chain]] <- value
    records$status[chain] <- fit_status(value)
    records$quality[chain] <- report$quality
    records$usable[chain] <- isTRUE(report$sampling_usable)
    records$error[chain] <- ""
  }
  completed <- sum(!vapply(fits, is.null, logical(1)))
  new(
    "ELresultMHChains",
    chains = fits,
    seeds = rng$seeds,
    initial_values = starts,
    records = records,
    status = .sampling_collection_status(chains, completed),
    diagnostics = .sampling_collection_metadata(
      batch, rng, chains, completed, "chain", start_strategy
    )
  )
}

#' Run independent MAMIS computations
#'
#' The adaptive importance sampler for Bayesian penalized empirical
#' likelihood follows Algorithm 2 of Chang, Tang and Zhu (2025).
#'
#' Runs several seeded copies of a MAMIS `ELproblem` under one control
#' contract. Successful fits are retained if another run raises an R-level
#' error. The returned collection supports cross-run estimate dispersion and
#' importance-weight stability diagnostics without changing the single-run
#' [psolve()] backend.
#' @details Use [SolverControl()] to set a worker limit for eligible
#'   independent runs. The adaptive batches within each MAMIS run remain
#'   sequential. `diagnostics(result)$parallel` records how the runs were executed.
#'
#' @param object An `ELproblem` with `method = "MAMIS"`.
#' @param runs Number of independent runs. At least two are required.
#' @param initial_values `NULL`, one numeric parameter vector, a
#'   parameter-by-run numeric matrix, or a list containing one vector per run.
#' @param seeds Optional distinct positive integer seeds. When omitted, seeds
#'   are generated from the caller's RNG stream and recorded in the result.
#' @param control Optional `SolverControl`; the problem control is used by
#'   default.
#' @param start_strategy Optional override of the problem's start policy.
#'   `"auto"` prepares a moment-balanced centre and lightly disperses default
#'   multi-run starts; `"user"` preserves supplied starts exactly.
#' @param start_control Optional named overrides for start preparation.
#' @param verbose Whether to forward backend progress messages.
#' @return An `ELresultMAMISRuns` object.
#' @inherit mh_chains references
#' @examples
#' \dontrun{
#' n <- 20L
#' r <- 10L
#' x <- matrix(rnorm(n * r), n)
#' moment <- Moment(
#'   g = function(theta, x) sweep(x, 2L, rep(theta, length.out = ncol(x)), "-"),
#'   x = x
#' )
#' problem <- ELproblem(
#'   moment, theta0 = c(0, 0), method = "MAMIS", tuning = 0.2
#' )
#' fits <- mamis_runs(problem, runs = 3L)
#' sampling_diagnostics(fits)
#' }
#' @export
mamis_runs <- function(object, runs = 4L, initial_values = NULL,
                       seeds = NULL, control = NULL, start_strategy = NULL,
                       start_control = NULL, verbose = FALSE) {
  if (!is(object, "ELproblem")) {
    stop("'object' must be an ELproblem.", call. = FALSE)
  }
  if (!identical(object@method, "MAMIS")) {
    stop("mamis_runs() requires an ELproblem with method = 'MAMIS'.",
         call. = FALSE)
  }
  if (length(runs) != 1L || !.is_integer_value(runs, lower = 2L)) {
    stop("'runs' must be an integer of at least two.", call. = FALSE)
  }
  runs <- as.integer(runs)
  if (is.null(control)) control <- object@control
  if (!is(control, "SolverControl")) {
    stop("'control' must be a SolverControl object.", call. = FALSE)
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("'verbose' must be TRUE or FALSE.", call. = FALSE)
  }
  options <- .as_legacy_solver_options(control, object@solveropt %||% list())
  .validate_batch_total(options$K_iter, options$nk0, options$nk_step, "MAMIS")
  if (is.null(start_strategy)) start_strategy <- object@start_strategy
  start_strategy <- .validate_start_strategy(start_strategy)
  if (is.null(start_control)) {
    start_control <- object@start_control
  } else {
    start_control <- .resolve_start_control(start_control, object@start_control)
  }

  rng <- .sampling_collection_seeds(seeds, runs, "run")
  on.exit(rng$restore(), add = TRUE)
  batch <- .run_sampling_collection(
    object, runs, initial_values, rng, "run", "MAMIS",
    start_strategy, start_control, control, verbose
  )
  starts <- batch$plan$requested
  execution <- batch$execution
  fits <- vector("list", runs)
  names(fits) <- colnames(starts)
  records <- data.frame(
    run = seq_len(runs),
    seed = rng$seeds,
    status = rep("R_error", runs),
    quality = rep("sampling-failed", runs),
    usable = rep(FALSE, runs),
    ess = rep(NA_real_, runs),
    ess_fraction = rep(NA_real_, runs),
    maximum_normalized_weight = rep(NA_real_, runs),
    error = rep("not run", runs),
    stringsAsFactors = FALSE
  )
  for (run in seq_len(runs)) {
    value <- execution$values[[run]]
    if (inherits(value, "error")) {
      records$error[run] <- conditionMessage(value)
      next
    }
    if (!is(value, "ELresultMAMIS")) {
      records$error[run] <- "The backend did not return an ELresultMAMIS object."
      next
    }
    fits[[run]] <- value
    records$status[run] <- fit_status(value)
    report <- tryCatch(diagnose(value), error = identity)
    if (inherits(report, "error")) {
      records$quality[run] <- "not-assessed"
      records$error[run] <- paste("diagnostic error:", conditionMessage(report))
    } else {
      records$quality[run] <- report$quality
      records$usable[run] <- isTRUE(report$sampling_usable)
      records$error[run] <- ""
    }
    weights <- tryCatch(
      importance_weights(value, normalize = TRUE),
      error = function(error) numeric(0)
    )
    if (length(weights)) {
      records$ess[run] <- 1 / sum(weights^2)
      records$ess_fraction[run] <- records$ess[run] / length(weights)
      records$maximum_normalized_weight[run] <- max(weights)
    }
  }
  completed <- sum(!vapply(fits, is.null, logical(1)))
  new(
    "ELresultMAMISRuns",
    runs = fits,
    seeds = rng$seeds,
    initial_values = starts,
    records = records,
    status = .sampling_collection_status(runs, completed),
    diagnostics = .sampling_collection_metadata(
      batch, rng, runs, completed, "run", start_strategy
    )
  )
}

#' @rdname chain_results
#' @aliases chain_results,ELresultMHChains-method
#' @export
setMethod("chain_results", "ELresultMHChains", function(
    object, successful = FALSE) {
  if (!is.logical(successful) || length(successful) != 1L || is.na(successful)) {
    stop("'successful' must be TRUE or FALSE.", call. = FALSE)
  }
  if (successful) {
    object@chains[!vapply(object@chains, is.null, logical(1))]
  } else {
    object@chains
  }
})

#' @rdname sampling-accessors
#' @export
setMethod("parameter_draws", "ELresultMHChains", function(
    object, retained = TRUE, ...) {
  lapply(object@chains, function(fit) {
    if (is.null(fit)) return(NULL)
    parameter_draws(fit, retained = retained)
  })
})

#' @rdname sampling-accessors
#' @export
setMethod("acceptance_rate", "ELresultMHChains", function(
    object, phase = c("sampling", "warmup", "overall"), ...) {
  phase <- match.arg(phase)
  values <- vapply(object@chains, function(fit) {
    if (is.null(fit)) return(NA_real_)
    acceptance_rate(fit, phase = phase)
  }, numeric(1))
  names(values) <- names(object@chains)
  values
})

#' @rdname result-diagnostics
#' @aliases fit_status,ELresultMHChains-method
#' @export
setMethod("fit_status", "ELresultMHChains", function(object) object@status)

#' @rdname result-diagnostics
#' @aliases diagnostics,ELresultMHChains-method
#' @export
setMethod("diagnostics", "ELresultMHChains", function(object) {
  utils::modifyList(object@diagnostics, list(chains = object@records))
})

#' @rdname proposal_history
#' @aliases proposal_history,ELresultMHChains-method
#' @export
setMethod("proposal_history", "ELresultMHChains", function(object, ...) {
  lapply(object@chains, function(fit) {
    if (is.null(fit)) return(NULL)
    proposal_history(fit, ...)
  })
})

#' @rdname run_results
#' @aliases run_results,ELresultMAMISRuns-method
#' @export
setMethod("run_results", "ELresultMAMISRuns", function(
    object, successful = FALSE) {
  if (!is.logical(successful) || length(successful) != 1L || is.na(successful)) {
    stop("'successful' must be TRUE or FALSE.", call. = FALSE)
  }
  if (successful) {
    object@runs[!vapply(object@runs, is.null, logical(1))]
  } else {
    object@runs
  }
})

#' @rdname sampling-accessors
#' @export
setMethod("parameter_draws", "ELresultMAMISRuns", function(
    object, retained = TRUE, ...) {
  lapply(object@runs, function(fit) {
    if (is.null(fit)) return(NULL)
    parameter_draws(fit, retained = retained)
  })
})

#' @rdname sampling-accessors
#' @export
setMethod("importance_weights", "ELresultMAMISRuns", function(
    object, normalize = TRUE, log = FALSE, ...) {
  lapply(object@runs, function(fit) {
    if (is.null(fit)) return(NULL)
    importance_weights(fit, normalize = normalize, log = log)
  })
})

#' @rdname sampling-accessors
#' @export
setMethod("effective_sample_size", "ELresultMAMISRuns", function(object, ...) {
  values <- vapply(object@runs, function(fit) {
    if (is.null(fit)) return(NA_real_)
    tryCatch(effective_sample_size(fit), error = function(error) NA_real_)
  }, numeric(1))
  names(values) <- names(object@runs)
  values
})

#' @rdname result-diagnostics
#' @aliases fit_status,ELresultMAMISRuns-method
#' @export
setMethod("fit_status", "ELresultMAMISRuns", function(object) object@status)

#' @rdname result-diagnostics
#' @aliases diagnostics,ELresultMAMISRuns-method
#' @export
setMethod("diagnostics", "ELresultMAMISRuns", function(object) {
  utils::modifyList(object@diagnostics, list(runs = object@records))
})

#' @rdname proposal_history
#' @aliases proposal_history,ELresultMAMISRuns-method
#' @export
setMethod("proposal_history", "ELresultMAMISRuns", function(object, ...) {
  lapply(object@runs, function(fit) {
    if (is.null(fit)) return(NULL)
    proposal_history(fit, ...)
  })
})
