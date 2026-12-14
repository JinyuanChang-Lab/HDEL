.default_start_control <- function() {
  list(
    max_iterations = 250L,
    relative_tolerance = 1e-10,
    ridge = 1e-6,
    balance_tolerance = 1e-8,
    improvement_tolerance = 1e-12,
    jitter_scale = 0.01
  )
}

.automatic_start_time_ceiling_seconds <- 3
.automatic_start_ndeps <- 1e-3

.start_elapsed_seconds <- function() {
  unname(proc.time()[["elapsed"]])
}

.new_start_time_limit_condition <- function() {
  structure(
    list(message = "The maximum automatic-start time was reached."),
    class = c("HDELStartTimeLimit", "error", "condition")
  )
}

.check_start_deadline <- function(deadline, clock) {
  if (clock() >= deadline) stop(.new_start_time_limit_condition())
  invisible(NULL)
}

.validate_start_strategy <- function(value) {
  if (!is.character(value) || length(value) != 1L || is.na(value) ||
      !value %in% c("auto", "user")) {
    stop("'start_strategy' must be either 'auto' or 'user'.", call. = FALSE)
  }
  value
}

.resolve_start_control <- function(value = list(), base = .default_start_control()) {
  .assert_named_list(value, "start_control")
  unknown <- setdiff(names(value), names(base))
  if (length(unknown)) {
    stop(
      "Unknown start control(s): ", paste(unknown, collapse = ", "),
      call. = FALSE
    )
  }
  out <- utils::modifyList(base, value)
  positive <- "relative_tolerance"
  nonnegative <- c(
    "ridge", "balance_tolerance", "improvement_tolerance", "jitter_scale"
  )
  for (name in positive) {
    if (!is.numeric(out[[name]]) || length(out[[name]]) != 1L ||
        !is.finite(out[[name]]) || out[[name]] <= 0) {
      stop("start_control$", name, " must be positive and finite.",
           call. = FALSE)
    }
  }
  for (name in nonnegative) {
    if (!is.numeric(out[[name]]) || length(out[[name]]) != 1L ||
        !is.finite(out[[name]]) || out[[name]] < 0) {
      stop("start_control$", name, " must be non-negative and finite.",
           call. = FALSE)
    }
  }
  out$max_iterations <- .validate_count(out$max_iterations, "start_control$max_iterations")
  out
}

.validate_parameter_seed <- function(theta, parameter_dim = NULL,
                                     parameter_names = NULL) {
  if (!is.null(parameter_dim)) {
    parameter_dim <- .validate_count(parameter_dim, "parameter_dim")
  }
  if (!is.null(parameter_names)) {
    if (!is.character(parameter_names) || !length(parameter_names) ||
        anyNA(parameter_names) || any(!nzchar(parameter_names)) ||
        anyDuplicated(parameter_names)) {
      stop(
        "'parameter_names' must contain distinct non-empty names.",
        call. = FALSE
      )
    }
    if (!is.null(parameter_dim) && length(parameter_names) != parameter_dim) {
      stop("'parameter_names' must match 'parameter_dim'.", call. = FALSE)
    }
    if (is.null(parameter_dim)) parameter_dim <- length(parameter_names)
  }

  source <- "user"
  if (is.null(theta)) {
    if (is.null(parameter_dim)) {
      stop(
        "Supply 'theta0', 'parameter_dim', or 'parameter_names'.",
        call. = FALSE
      )
    }
    theta <- numeric(parameter_dim)
    source <- "zero_default"
  }
  if (!is.numeric(theta) || !length(theta) || anyNA(theta) ||
      any(!is.finite(theta))) {
    stop("'theta0' must be a finite non-empty numeric vector.", call. = FALSE)
  }
  supplied_names <- names(theta)
  theta <- as.numeric(theta)
  if (!is.null(parameter_dim) && length(theta) != parameter_dim) {
    stop("length(theta0) must match 'parameter_dim'.", call. = FALSE)
  }
  if (!is.null(parameter_names)) {
    if (length(parameter_names) != length(theta)) {
      stop("'parameter_names' must match length(theta0).", call. = FALSE)
    }
    names(theta) <- parameter_names
  } else {
    if (is.null(supplied_names) || length(supplied_names) != length(theta) ||
        any(!nzchar(supplied_names)) || anyDuplicated(supplied_names)) {
      names(theta) <- paste0("theta", seq_along(theta))
    } else {
      names(theta) <- supplied_names
    }
  }
  list(theta = theta, source = source)
}

.start_moment_indices <- function(problem, moment_dimension) {
  specification <- problem@misspecification
  if (!is.null(specification) &&
      identical(specification@model, "known_valid_moments")) {
    indices <- sort(as.integer(specification@correct_index))
  } else {
    indices <- seq_len(moment_dimension)
  }
  if (!length(indices) || any(indices < 1L) || any(indices > moment_dimension)) {
    stop("The start initializer received invalid moment indices.", call. = FALSE)
  }
  indices
}

.start_moment_summary <- function(problem, theta, indices = NULL,
                                  record_snapshot = FALSE) {
  moments <- .problem_moment_fun(problem)(theta)
  if (!is.matrix(moments) || !nrow(moments) || !ncol(moments) ||
      any(!is.finite(moments))) {
    stop("The moment function is not finite at the proposed start.",
         call. = FALSE)
  }
  if (is.null(indices)) indices <- .start_moment_indices(problem, ncol(moments))
  means <- colMeans(moments)[indices]
  list(
    indices = as.integer(indices),
    sample_size = nrow(moments),
    moment_dimension = ncol(moments),
    means = means,
    criterion = sum(means^2),
    max_abs_mean = max(abs(means)),
    snapshot = if (record_snapshot) .fit_moment_snapshot(moments) else NULL
  )
}

.project_sampling_start <- function(theta, options) {
  bounds <- attr(options, "hdel_sampling_bounds")
  bound <- options$beta_bound
  norm_type <- options$beta_norm
  if (!is.null(bounds)) {
    projected <- pmax(pmin(theta, bounds[, 2L]), bounds[, 1L])
  } else if (is.infinite(bound)) {
    return(theta)
  } else if (identical(norm_type, "inf")) {
    projected <- pmax(pmin(theta, bound), -bound)
  } else {
    projected <- theta
    size <- if (identical(norm_type, "l1")) sum(abs(theta)) else
      sqrt(sum(theta^2))
    if (is.finite(size) && size > bound) projected <- theta * (bound / size)
  }
  names(projected) <- names(theta)
  projected
}

.prepare_problem_start <- function(problem, theta,
                                   strategy = problem@start_strategy,
                                   start_control = problem@start_control,
                                   method = problem@method,
                                   solver_control = problem@control,
                                   seed_source = problem@theta0_source,
                                   .time_ceiling_seconds =
                                     .automatic_start_time_ceiling_seconds,
                                   .clock = .start_elapsed_seconds,
                                   sampling_options = NULL) {
  strategy <- .validate_start_strategy(strategy)
  start_control <- .resolve_start_control(start_control)
  if (!is.numeric(.time_ceiling_seconds) ||
      length(.time_ceiling_seconds) != 1L ||
      !is.finite(.time_ceiling_seconds) || .time_ceiling_seconds <= 0) {
    stop("Internal automatic-start time ceiling must be positive and finite.",
         call. = FALSE)
  }
  if (!is.function(.clock)) {
    stop("Internal automatic-start clock must be a function.", call. = FALSE)
  }
  started <- .clock()
  deadline <- started + .time_ceiling_seconds
  if (.is_formula_moment(problem@moment)) {
    theta <- .order_named_theta(theta, names(problem@theta0))
  }
  seed <- .validate_parameter_seed(
    theta, parameter_dim = length(problem@theta0),
    parameter_names = names(problem@theta0)
  )$theta
  requested_seed <- seed
  parameter_bound <- .problem_bound(problem)
  .check_problem_start(seed, parameter_bound)
  sampling <- method %in% c("MH", "MAMIS")
  if (sampling && is.null(parameter_bound)) {
    if (is.null(sampling_options)) {
      sampling_options <- .as_legacy_solver_options(
        solver_control, problem@solveropt %||% list()
      )
    }
    .validate_sampling_bounds(attr(sampling_options, "hdel_sampling_bounds"),
                              length(seed))
    seed <- .project_sampling_start(seed, sampling_options)
    if (identical(strategy, "user") && any(seed != requested_seed)) {
      stop("The initial ", method, " parameter lies outside the configured domain.",
           call. = FALSE)
    }
  }
  seed_summary <- tryCatch(
    .start_moment_summary(problem, seed, record_snapshot = TRUE), error = identity
  )
  diagnostics <- list(
    requested_strategy = strategy,
    seed_source = seed_source,
    seed = requested_seed,
    used = FALSE,
    status = "user_start",
    optimizer_converged = NA,
    optimizer_code = NA_integer_,
    initial_criterion = if (inherits(seed_summary, "error")) Inf else
      seed_summary$criterion,
    final_criterion = if (inherits(seed_summary, "error")) Inf else
      seed_summary$criterion,
    initial_max_abs_moment_mean = if (inherits(seed_summary, "error")) Inf else
      seed_summary$max_abs_mean,
    final_max_abs_moment_mean = if (inherits(seed_summary, "error")) Inf else
      seed_summary$max_abs_mean,
    moment_indices = if (inherits(seed_summary, "error")) integer(0) else
      seed_summary$indices,
    sample_size = if (inherits(seed_summary, "error")) NA_integer_ else
      as.integer(seed_summary$sample_size),
    parameter_dimension = length(seed),
    moment_dimension = if (inherits(seed_summary, "error")) NA_integer_ else
      as.integer(seed_summary$moment_dimension),
    time_ceiling_seconds = if (identical(strategy, "auto")) {
      .time_ceiling_seconds
    } else {
      NA_real_
    },
    elapsed_seconds = 0,
    timed_out = FALSE,
    objective_calls = 0L,
    gradient_starts = 0L,
    completed_gradients = 0L,
    fallback = FALSE,
    message = if (inherits(seed_summary, "error")) conditionMessage(seed_summary) else ""
  )
  if (any(seed != requested_seed)) {
    diagnostics$seed_projected <- TRUE
    diagnostics$moment_anchor <- seed
  }
  finish <- function(value) {
    diagnostics$elapsed_seconds <- max(0, .clock() - started)
    list(value = value, diagnostics = diagnostics,
         moment_snapshot = if (!inherits(seed_summary, "error")) seed_summary$snapshot)
  }
  if (identical(strategy, "user")) {
    return(finish(seed))
  }
  if (inherits(seed_summary, "error")) {
    diagnostics$status <- "auto_fallback_invalid_seed"
    diagnostics$fallback <- TRUE
    warning(
      "Automatic start preparation could not evaluate the zero/user seed: ",
      diagnostics$message, " The original seed is retained.", call. = FALSE
    )
    return(finish(seed))
  }
  # Skip dense balancing when p >= n to avoid interpolating sample moments.
  if (length(seed) >= seed_summary$sample_size) {
    diagnostics$status <- "auto_skipped_high_dimensional_parameter"
    diagnostics$message <- paste(
      "Automatic moment balancing was skipped because the parameter",
      "dimension is at least the sample size; the stored zero/user seed",
      "was retained."
    )
    return(finish(seed))
  }
  if (.clock() >= deadline) {
    diagnostics$status <- "auto_fallback_time_limit"
    diagnostics$timed_out <- TRUE
    diagnostics$fallback <- TRUE
    diagnostics$message <- paste(
      "Automatic start preparation reached its internal three-second",
      "ceiling before optimization; the original seed was retained."
    )
    return(finish(seed))
  }
  if (seed_summary$max_abs_mean <= start_control$balance_tolerance) {
    diagnostics$status <- "already_balanced"
    return(finish(seed))
  }

  objective_calls <- 0L
  gradient_starts <- 0L
  completed_gradients <- 0L
  best_value <- seed
  best_summary <- seed_summary
  best_penalized <- seed_summary$criterion
  best_updated <- FALSE

  normalize_candidate <- function(candidate) {
    candidate <- as.numeric(candidate)
    names(candidate) <- names(seed)
    if (!is.null(parameter_bound)) {
      candidate[] <- pmin(parameter_bound, pmax(-parameter_bound, candidate))
    } else if (sampling) {
      candidate <- .project_sampling_start(candidate, sampling_options)
    }
    candidate
  }
  evaluate_objective <- function(candidate, stable_candidate) {
    .check_start_deadline(deadline, .clock)
    evaluated_candidate <- normalize_candidate(candidate)
    objective_calls <<- objective_calls + 1L
    summary <- tryCatch(
      .start_moment_summary(
        problem, evaluated_candidate, seed_summary$indices
      ),
      error = function(error) NULL
    )
    value <- if (is.null(summary) || !is.finite(summary$criterion)) {
      sqrt(.Machine$double.xmax)
    } else {
      summary$criterion + start_control$ridge *
        sum((evaluated_candidate - seed)^2)
    }
    if (isTRUE(stable_candidate) && is.finite(value) &&
        value < best_penalized) {
      best_value <<- evaluated_candidate
      best_summary <<- summary
      best_penalized <<- value
      best_updated <<- TRUE
    }
    .check_start_deadline(deadline, .clock)
    value
  }
  objective <- function(candidate) {
    evaluate_objective(candidate, stable_candidate = TRUE)
  }
  gradient <- function(candidate) {
    gradient_starts <<- gradient_starts + 1L
    # Only completed BFGS iterates are eligible on timeout.
    evaluate_objective(candidate, stable_candidate = TRUE)
    value <- numeric(length(candidate))
    for (coordinate in seq_along(candidate)) {
      upper_candidate <- lower_candidate <- candidate
      upper_candidate[coordinate] <-
        upper_candidate[coordinate] + .automatic_start_ndeps
      lower_candidate[coordinate] <-
        lower_candidate[coordinate] - .automatic_start_ndeps
      if (!is.null(parameter_bound)) {
        upper_candidate <- normalize_candidate(upper_candidate)
        lower_candidate <- normalize_candidate(lower_candidate)
      }
      upper <- evaluate_objective(
        upper_candidate, stable_candidate = FALSE
      )
      lower <- evaluate_objective(
        lower_candidate, stable_candidate = FALSE
      )
      width <- if (is.null(parameter_bound)) 2 * .automatic_start_ndeps else
        upper_candidate[coordinate] - lower_candidate[coordinate]
      value[coordinate] <- if (width > 0) (upper - lower) / width else 0
    }
    completed_gradients <<- completed_gradients + 1L
    value
  }
  optimization <- tryCatch(
    if (is.null(parameter_bound)) {
      stats::optim(seed, objective, gr = gradient, method = "BFGS",
                   control = list(maxit = start_control$max_iterations,
                                  reltol = start_control$relative_tolerance))
    } else {
      stats::optim(seed, objective, gr = gradient, method = "L-BFGS-B",
                   lower = -parameter_bound, upper = parameter_bound,
                   control = list(maxit = start_control$max_iterations,
                                  factr = start_control$relative_tolerance / .Machine$double.eps))
    },
    HDELStartTimeLimit = identity,
    error = identity
  )
  timed_out <- inherits(optimization, "HDELStartTimeLimit")
  failed <- inherits(optimization, "error") && !timed_out
  if (!timed_out && !failed) {
    final_evaluation <- tryCatch(
      evaluate_objective(optimization$par, stable_candidate = TRUE),
      HDELStartTimeLimit = identity,
      error = identity
    )
    if (inherits(final_evaluation, "HDELStartTimeLimit")) {
      timed_out <- TRUE
    } else if (inherits(final_evaluation, "error")) {
      failed <- TRUE
      optimization <- final_evaluation
    }
  }

  diagnostics$timed_out <- timed_out
  diagnostics$objective_calls <- objective_calls
  diagnostics$gradient_starts <- gradient_starts
  diagnostics$completed_gradients <- completed_gradients
  diagnostics$optimizer_converged <-
    !timed_out && !failed && identical(optimization$convergence, 0L)
  diagnostics$optimizer_code <- if (!timed_out && !failed) {
    as.integer(optimization$convergence)
  } else {
    NA_integer_
  }
  diagnostics$optimizer_counts <- if (!timed_out && !failed) {
    optimization$counts
  } else {
    stats::setNames(
      c(objective_calls, completed_gradients), c("function", "gradient")
    )
  }

  if (failed) {
    diagnostics$status <- "auto_fallback_optimizer_error"
    diagnostics$fallback <- TRUE
    diagnostics$message <- conditionMessage(optimization)
    warning(
      "Automatic start preparation failed: ", diagnostics$message,
      " The original seed is retained.", call. = FALSE
    )
    return(finish(seed))
  }

  improved <- best_updated && is.finite(best_summary$criterion) &&
    best_summary$criterion <= seed_summary$criterion +
      start_control$improvement_tolerance
  diagnostics$used <- isTRUE(improved)
  if (isTRUE(improved)) {
    diagnostics$status <- if (timed_out) {
      "auto_balanced_time_limit"
    } else if (diagnostics$optimizer_converged) {
      "auto_balanced"
    } else {
      "auto_balanced_work_limited"
    }
    diagnostics$final_criterion <- best_summary$criterion
    diagnostics$final_max_abs_moment_mean <- best_summary$max_abs_mean
    if (timed_out) {
      diagnostics$message <- paste(
        "Automatic start preparation reached its internal three-second",
        "ceiling; the best complete stable candidate was retained."
      )
    }
    return(finish(best_value))
  }

  diagnostics$status <- if (timed_out) {
    "auto_fallback_time_limit"
  } else {
    "auto_fallback_no_improvement"
  }
  diagnostics$fallback <- TRUE
  diagnostics$message <- if (timed_out) {
    paste(
      "Automatic start preparation reached its internal three-second",
      "ceiling without a better stable candidate; the original seed was retained."
    )
  } else {
    "The prepared start did not improve the moment-balance criterion."
  }
  if (!timed_out) {
    warning(diagnostics$message, " The original seed is retained.",
            call. = FALSE)
  }
  finish(seed)
}

.attach_start_diagnostics <- function(result, preparation) {
  if (!is(result, "ELresult") || !is.list(preparation) ||
      !is.list(preparation$diagnostics)) {
    return(result)
  }
  result@diagnostics$start <- preparation$diagnostics
  result@diagnostics$start$actual <- as.numeric(preparation$value)
  names(result@diagnostics$start$actual) <- names(preparation$value)
  result
}
