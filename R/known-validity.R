.known_validity_moment_matrix <- function(problem, theta) {
  moments <- .problem_moment_fun(problem)(theta)
  if (!is.matrix(moments) || !nrow(moments) || !ncol(moments) ||
      any(!is.finite(moments))) {
    stop(
      "The moment function must return a finite, non-empty matrix for the known-validity estimator.",
      call. = FALSE
    )
  }
  moments
}

.known_validity_stage_fit <- function(problem, initial_parameter,
                                      misspecification, control,
                                      solveropt = list(), scad_shape = 3.7,
                                      verbose = FALSE) {
  stage_specification <- list(
    name = "estimation",
    profile = "known_validity",
    valid_moments = misspecification@correct_index,
    xi_tuning = misspecification@pi,
    lambda_tuning = misspecification@nu
  )
  .fit_misspecification_stage(
    problem = problem,
    stage_specification = stage_specification,
    initial_parameter = initial_parameter,
    misspecification = misspecification,
    control = control,
    solveropt = solveropt,
    scad_shape = scad_shape,
    verbose = verbose
  )
}

.make_known_validity_result <- function(problem, estimation,
                                        misspecification,
                                        control = problem@control,
                                        adapter = NULL,
                                        execution = NULL) {
  p <- length(problem@theta0)
  parameter <- as.numeric(estimation$theta)
  theta <- parameter[seq_len(p)]
  moments <- .known_validity_moment_matrix(problem, theta)
  r <- ncol(moments)
  known_valid <- sort(as.integer(misspecification@correct_index))
  uncertain <- setdiff(seq_len(r), known_valid)
  if (length(parameter) != p + length(uncertain)) {
    stop("The known-validity stage returned an incompatible parameter dimension.",
         call. = FALSE)
  }

  names(theta) <- names(problem@theta0)
  xi <- if (length(uncertain)) parameter[p + seq_along(uncertain)] else numeric(0)
  names(xi) <- if (length(uncertain)) paste0("moment_", uncertain) else NULL
  tolerance <- control@outer$zero_tolerance %||% 1e-6
  selected_invalid <- uncertain[abs(xi) > tolerance]
  selected_valid <- sort(c(known_valid, uncertain[abs(xi) <= tolerance]))
  quality <- .misspec_stage_quality(estimation)
  certified <- .misspec_stage_certified(estimation)

  diagnostics <- estimation$diagnostics %||% list()
  diagnostics$status <- as.character(estimation$status)
  diagnostics$converged <- certified
  diagnostics$model <- "known_valid_moments"
  diagnostics$validity <- "known_subset"
  diagnostics$two_stage <- FALSE
  diagnostics$statistical_stages <- 1L
  diagnostics$statistical_completion <- "one-stage"
  diagnostics$quality <- quality$level
  diagnostics$quality_reason <- quality$reason
  diagnostics$known_valid_index <- known_valid
  diagnostics$uncertain_index <- as.integer(uncertain)
  diagnostics$selected_valid_index <- as.integer(selected_valid)
  diagnostics$selected_invalid_index <- as.integer(selected_invalid)
  diagnostics$xi_index <- as.integer(uncertain)
  diagnostics$stage_status <- list(estimation = estimation$status)
  diagnostics$stage_tuning <- list(
    estimation = list(
      xi_tuning = misspecification@pi,
      lambda_tuning = misspecification@nu,
      pi = misspecification@pi,
      nu = misspecification@nu
    )
  )
  diagnostics$stages <- list(estimation = estimation$diagnostics)
  diagnostics$stage_plan <- list(
    model = "known_valid_moments",
    stages = "estimation",
    completed_stages = execution$completed_stages %||% "estimation",
    blocked_stage = execution$blocked_stage %||% NULL,
    transition_policy = "none"
  )
  diagnostics$paper_contract_verified <- TRUE
  diagnostics$activation_scope <- if (misspecification@penalize_theta) {
    "known_validity_high_dimensional_theta"
  } else {
    "known_validity_low_dimensional_theta"
  }

  stage_record <- .misspec_stage_record(
    estimation, p, length(uncertain),
    misspecification@pi, misspecification@nu,
    xi_index = uncertain
  )
  cpp_result <- list(
    theta = theta,
    xi = xi,
    lambda = estimation$lambda,
    B_iter = estimation$theta_iter,
    val_iter = estimation$val_iter,
    correct_index = as.integer(selected_valid),
    mis_index = as.integer(selected_invalid),
    known_valid_index = known_valid,
    uncertain_index = as.integer(uncertain),
    selected_valid_index = as.integer(selected_valid),
    selected_invalid_index = as.integer(selected_invalid),
    xi_index = as.integer(uncertain),
    niter = as.integer(estimation$niter),
    converged = certified,
    status = as.character(estimation$status),
    diagnostics = diagnostics,
    stages = list(estimation = stage_record),
    method = "MISSPEC"
  )
  make_ELresult(cpp_result, control = control, adapter = adapter)
}

.solve_known_validity <- function(problem, theta0, misspecification,
                                  control, penalty, multiplier_penalty,
                                  solveropt = list(), verbose = FALSE) {
  if (!identical(penalty@type, "SCAD")) {
    stop(
      "The known-valid-subset paper profile fixes the outer penalty to SCAD.",
      call. = FALSE
    )
  }
  plan <- .make_misspecification_plan(
    problem = problem,
    theta0 = theta0,
    misspecification = misspecification,
    stage_transition = "strict"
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
  estimation <- execution$stages$estimation
  adapter <- .profile_adapter(
    "MISSPEC", penalty, misspecification, multiplier_penalty
  )
  .make_known_validity_result(
    problem, estimation, misspecification,
    control = control, adapter = adapter,
    execution = execution
  )
}
