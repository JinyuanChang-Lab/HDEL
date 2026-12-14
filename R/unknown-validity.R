.unknown_moment_matrix <- function(problem, theta) {
  moments <- .problem_moment_fun(problem)(theta)
  if (!is.matrix(moments) || !nrow(moments) || !ncol(moments) ||
      any(!is.finite(moments))) {
    stop(
      "The moment function must return a finite, non-empty matrix for the unknown-validity estimator.",
      call. = FALSE
    )
  }
  moments
}

.unknown_stage_fit <- function(problem, stage, initial_parameter,
                               initial_theta = NULL, pi, nu,
                               misspecification, control,
                               solveropt = list(),
                               scad_shape = problem@penalty@a,
                               verbose = FALSE) {
  stage_specification <- list(
    name = stage,
    profile = "unknown_validity",
    xi_tuning = pi,
    lambda_tuning = nu
  )
  .fit_misspecification_stage(
    problem = problem,
    stage_specification = stage_specification,
    initial_parameter = initial_parameter,
    initial_theta = initial_theta,
    misspecification = misspecification,
    control = control,
    solveropt = solveropt,
    scad_shape = scad_shape,
    verbose = verbose
  )
}

.unknown_adaptive_metadata <- function(problem, initial_theta,
                                       misspecification) {
  moments <- .unknown_moment_matrix(problem, initial_theta)
  means <- colMeans(moments)
  floor <- misspecification@adaptive_floor
  denominators <- abs(means)
  clipped <- rep(FALSE, length(denominators))
  if (floor > 0) {
    clipped <- denominators < floor
    denominators <- pmax(denominators, floor)
  }
  list(
    initial_moment_means = means,
    multiplier_weights = pmax(abs(means), misspecification@tau),
    reciprocal_weights = 1 / denominators,
    adaptive_floor = floor,
    clipped_coordinates = as.integer(which(clipped)),
    clipped_count = sum(clipped),
    literal_formula = identical(floor, 0)
  )
}

.make_unknown_validity_result <- function(problem, initial, adaptive = NULL,
                                          initial_tuning,
                                          adaptive_tuning = initial_tuning,
                                          misspecification =
                                            problem@misspecification,
                                          control = problem@control,
                                          adapter = NULL,
                                          stage_transition = "adaptive",
                                          execution = NULL) {
  p <- length(problem@theta0)
  initial_parameter <- as.numeric(initial$theta)
  r <- length(initial_parameter) - p
  if (r <= 0L) stop("The initial stage did not return auxiliary coordinates.",
                    call. = FALSE)
  terminal <- if (is.null(adaptive)) initial else adaptive
  terminal_parameter <- as.numeric(terminal$theta)
  if (length(terminal_parameter) != p + r) {
    stop("The two stages returned incompatible parameter dimensions.",
         call. = FALSE)
  }

  theta <- terminal_parameter[seq_len(p)]
  names(theta) <- names(problem@theta0)
  xi <- terminal_parameter[p + seq_len(r)]
  initial_theta <- initial_parameter[seq_len(p)]
  names(initial_theta) <- names(problem@theta0)
  adaptive_metadata <- if (!is.null(adaptive)) {
    .unknown_adaptive_metadata(
      problem, initial_theta, misspecification
    )
  } else NULL

  initial_quality <- .misspec_stage_quality(initial)
  adaptive_quality <- if (is.null(adaptive)) {
    list(level = "not-run", reason = "The adaptive stage was not run.")
  } else {
    .misspec_stage_quality(adaptive)
  }
  initial_certified <- .misspec_stage_certified(initial)
  adaptive_certified <- !is.null(adaptive) &&
    .misspec_stage_certified(adaptive)
  adaptive_certificate_only <- identical(stage_transition, "adaptive")
  converged <- adaptive_certified && (initial_certified || adaptive_certificate_only)
  quality <- if (is.null(adaptive)) {
    "failed"
  } else if (converged) {
    "strict-certified"
  } else if (adaptive_certificate_only) {
    adaptive_quality$level
  } else if (
    initial_quality$level %in% c("strict-certified", "balanced-approximate") &&
      adaptive_quality$level %in% c("strict-certified", "balanced-approximate")
  ) {
    "balanced-approximate"
  } else {
    "failed"
  }
  quality_reason <- if (converged && adaptive_certificate_only) {
    "The adaptive stage passed its strict numerical certificate."
  } else if (adaptive_certificate_only && !is.null(adaptive)) {
    adaptive_quality$reason
  } else if (identical(quality, "strict-certified")) {
    "Both statistical stages passed the strict numerical certificate."
  } else if (identical(quality, "balanced-approximate")) {
    "Both statistical stages completed under the strict-or-balanced numerical contract."
  } else if (is.null(adaptive)) {
    "The requested two-stage estimator is incomplete because the adaptive stage was not run."
  } else {
    "At least one statistical stage failed the balanced numerical-quality contract."
  }
  status <- if (converged) {
    "converged"
  } else if (is.null(adaptive)) {
    if (adaptive_certificate_only && identical(initial$status, "converged")) {
      "initial_stage_invalid_adaptive_input"
    } else {
      paste0("initial_stage_", initial$status)
    }
  } else {
    paste0("adaptive_stage_", adaptive$status)
  }

  tolerance <- control@outer$zero_tolerance %||% 1e-6
  diagnostics <- terminal$diagnostics %||% list()
  diagnostics$status <- status
  diagnostics$converged <- converged
  diagnostics$model <- "unknown_moment_validity"
  diagnostics$validity <- "unknown"
  diagnostics$two_stage <- TRUE
  diagnostics$statistical_stages <- 2L
  diagnostics$quality <- quality
  diagnostics$quality_reason <- quality_reason
  diagnostics$initial_stage_certified <- initial_certified
  diagnostics$adaptive_stage_certified <- adaptive_certified
  if (adaptive_certificate_only) diagnostics$certification_scope <- "adaptive"
  diagnostics$initial_stage_quality <- initial_quality$level
  diagnostics$adaptive_stage_quality <- adaptive_quality$level
  diagnostics$stage_transition_policy <- stage_transition
  diagnostics$stage_transition_used <- if (is.null(execution)) {
    !initial_certified && !is.null(adaptive)
  } else {
    isTRUE(execution$transition_used)
  }
  diagnostics$stage_plan <- list(
    model = "unknown_moment_validity",
    stages = c("initial", "adaptive"),
    completed_stages = execution$completed_stages %||%
      if (is.null(adaptive)) "initial" else c("initial", "adaptive"),
    blocked_stage = execution$blocked_stage %||% NULL,
    transition_policy = stage_transition
  )
  diagnostics$statistical_completion <- if (is.null(adaptive)) {
    "initial-only"
  } else {
    "two-stage"
  }
  diagnostics$stage_status <- list(
    initial = initial$status,
    adaptive = if (is.null(adaptive)) "not_run" else adaptive$status
  )
  diagnostics$stage_tuning <- list(
    initial = initial_tuning,
    adaptive = adaptive_tuning
  )
  diagnostics$adaptive_weights <- adaptive_metadata
  diagnostics$known_valid_index <- integer(0)
  diagnostics$uncertain_index <- seq_len(r)
  diagnostics$selected_valid_index <- as.integer(which(abs(xi) <= tolerance))
  diagnostics$selected_invalid_index <- as.integer(which(abs(xi) > tolerance))
  diagnostics$xi_index <- seq_len(r)
  diagnostics$stages <- list(
    initial = initial$diagnostics,
    adaptive = if (is.null(adaptive)) NULL else adaptive$diagnostics
  )
  diagnostics$paper_contract_verified <- TRUE
  diagnostics$activation_scope <- "unknown_validity_without_high_dimensional_theta_penalty"

  cpp_result <- list(
    theta = theta,
    xi = xi,
    lambda = terminal$lambda,
    B_iter = terminal$theta_iter,
    val_iter = terminal$val_iter,
    correct_index = as.integer(which(abs(xi) <= tolerance)),
    mis_index = as.integer(which(abs(xi) > tolerance)),
    known_valid_index = integer(0),
    uncertain_index = seq_len(r),
    selected_valid_index = as.integer(which(abs(xi) <= tolerance)),
    selected_invalid_index = as.integer(which(abs(xi) > tolerance)),
    xi_index = seq_len(r),
    niter = as.integer(initial$niter + if (is.null(adaptive)) 0L else adaptive$niter),
    converged = converged,
    status = status,
    diagnostics = diagnostics,
    stages = list(
      initial = .misspec_stage_record(
        initial, p, r, initial_tuning$pi, initial_tuning$nu
      ),
      adaptive = .misspec_stage_record(
        adaptive, p, r, adaptive_tuning$pi, adaptive_tuning$nu
      )
    ),
    method = "MISSPEC"
  )
  make_ELresult(cpp_result, control = control, adapter = adapter)
}

.solve_unknown_validity <- function(problem, theta0,
                                    misspecification, control, penalty,
                                    multiplier_penalty,
                                    solveropt = list(), verbose = FALSE,
                                    stage_transition = "adaptive") {
  if (isTRUE(misspecification@penalize_theta)) {
    stop(
      "The paper's modified high-dimensional-theta penalty is not active yet. ",
      "Set penalize_theta = FALSE only when the structural parameter is treated ",
      "as low-dimensional.",
      call. = FALSE
    )
  }
  plan <- .make_misspecification_plan(
    problem = problem,
    theta0 = theta0,
    misspecification = misspecification,
    stage_transition = stage_transition
  )
  execution <- .run_misspecification_plan(
    plan = plan,
    problem = problem,
    misspecification = misspecification,
    control = control,
    solveropt = solveropt,
    scad_shape = penalty@a,
    verbose = verbose
  )
  initial <- execution$stages$initial
  adaptive <- execution$stages$adaptive
  initial_tuning <- .misspecification_stage_tuning(plan$stages$initial)
  adaptive_tuning <- .misspecification_stage_tuning(plan$stages$adaptive)
  adapter <- .profile_adapter(
    "MISSPEC", penalty, misspecification, multiplier_penalty
  )
  .make_unknown_validity_result(
    problem, initial, adaptive,
    initial_tuning = initial_tuning,
    adaptive_tuning = adaptive_tuning,
    misspecification = misspecification,
    control = control, adapter = adapter,
    stage_transition = stage_transition,
    execution = execution
  )
}
