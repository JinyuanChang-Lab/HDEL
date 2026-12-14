.misspec_stage_certified <- function(stage) {
  if (!is.list(stage) || !isTRUE(stage$converged) ||
      !is.list(stage$diagnostics)) {
    return(FALSE)
  }
  diagnostics <- stage$diagnostics
  isTRUE(diagnostics$inner_solver_converged) &&
    isTRUE(diagnostics$inner_kkt_passed) &&
    isTRUE(diagnostics$outer_stationarity_passed) &&
    is.finite(diagnostics$parameter_projection_residual %||% Inf) &&
    diagnostics$parameter_projection_residual <=
      (diagnostics$outer_stationarity_threshold %||% 0)
}

.misspec_stage_quality <- function(stage) {
  if (!is.list(stage) || !is.list(stage$diagnostics)) {
    return(list(
      level = "failed",
      reason = "The stage did not return a complete diagnostic record."
    ))
  }
  quality <- .optimizer_quality(
    method = "MISSPEC",
    status = as.character(stage$status %||% "not_assessed"),
    converged = isTRUE(stage$converged),
    diagnostics = stage$diagnostics,
    parameter = as.numeric(stage$theta %||% numeric(0)),
    lambda = as.numeric(stage$lambda %||% numeric(0)),
    objective_path = as.numeric(stage$val_iter %||% numeric(0))
  )
  if (identical(quality$level, "strict-certified") &&
      !.misspec_stage_certified(stage)) {
    quality$level <- "failed"
    quality$reason <- paste(
      "The stage did not satisfy the explicit inner KKT, outer stationarity,",
      "and projection certificate."
    )
  }
  quality
}

.misspec_stage_transition_eligible <- function(stage, policy, problem, r,
                                              misspecification, control) {
  if (!.adaptive_initial_ready(stage, problem, r, misspecification, control)) {
    return(FALSE)
  }
  if (identical(policy, "adaptive")) return(TRUE)
  quality <- .misspec_stage_quality(stage)$level
  identical(quality, "strict-certified") ||
    (identical(policy, "approximate") &&
       identical(quality, "balanced-approximate"))
}

.adaptive_initial_ready <- function(stage, problem, r, misspecification,
                                    control) {
  if (!is.list(stage) || !is.list(stage$diagnostics)) return(FALSE)
  d <- stage$diagnostics
  p <- length(problem@theta0)
  projection <- d$parameter_projection_residual
  values <- as.numeric(stage$val_iter)
  if (!isTRUE(stage$status %in% c("converged", "max_iterations",
        "inner_call_limit", "line_search_failed")) ||
      length(stage$theta) != p + r || !all(is.finite(stage$theta)) ||
      length(stage$lambda) != r || !all(is.finite(stage$lambda)) ||
      !isTRUE(d$inner_solver_converged) || !isTRUE(d$inner_kkt_passed) ||
      !isTRUE(d$inner_domain_valid) || isTRUE(d$inner_unbounded) ||
      isTRUE(d$inner_work_limit_reached) ||
      length(projection) != 1L || !is.finite(projection) ||
      projection < 0 || projection > control@outer$zero_tolerance ||
      !length(values) || !all(is.finite(values)) ||
      !.objective_path_monotone(values)) return(FALSE)

  weights <- tryCatch(.unknown_adaptive_metadata(
    problem, as.numeric(stage$theta[seq_len(p)]), misspecification
  ), error = function(e) NULL)
  valid_weights <- function(x) length(x) == r && all(is.finite(x) & x > 0)
  valid_weights(weights$multiplier_weights) &&
    valid_weights(weights$reciprocal_weights)
}

.misspec_stage_record <- function(stage, p, r, pi, nu,
                                  xi_index = seq_len(r)) {
  if (is.null(stage)) return(NULL)
  list(
    theta = structure(as.numeric(stage$theta[seq_len(p)]),
                      names = names(stage$theta)[seq_len(p)]),
    xi = as.numeric(stage$theta[p + seq_len(r)]),
    lambda = as.numeric(stage$lambda),
    parameter_path = stage$theta_iter,
    objective_path = as.numeric(stage$val_iter),
    iterations = as.integer(stage$niter),
    status = as.character(stage$status),
    converged = isTRUE(stage$converged),
    xi_index = as.integer(xi_index),
    certified = .misspec_stage_certified(stage),
    quality = .misspec_stage_quality(stage)$level,
    tuning = list(
      xi_tuning = pi, lambda_tuning = nu,
      pi = pi, nu = nu
    ),
    diagnostics = stage$diagnostics
  )
}

.misspecification_stage_tuning <- function(stage_specification) {
  list(
    xi_tuning = stage_specification$xi_tuning,
    lambda_tuning = stage_specification$lambda_tuning,
    pi = stage_specification$xi_tuning,
    nu = stage_specification$lambda_tuning
  )
}

.make_misspecification_plan <- function(
    problem, theta0 = problem@theta0,
    misspecification = problem@misspecification,
    stage_transition = "adaptive") {
  stage_transition <- match.arg(stage_transition, c("adaptive", "strict", "approximate"))
  model <- misspecification@model
  p <- length(theta0)

  if (identical(model, "known_valid_moments")) {
    moments <- .known_validity_moment_matrix(problem, theta0)
    r <- ncol(moments)
    known_valid <- sort(as.integer(misspecification@correct_index))
    uncertain <- setdiff(seq_len(r), known_valid)
    xi0 <- if (length(uncertain)) {
      colMeans(moments[, uncertain, drop = FALSE])
    } else {
      numeric(0)
    }
    stages <- list(
      estimation = list(
        name = "estimation",
        profile = "known_validity",
        start = "plan",
        initial_parameter = c(theta0, xi0),
        initial_theta_source = "none",
        requires_transition = FALSE,
        xi_index = as.integer(uncertain),
        valid_moments = known_valid,
        xi_tuning = misspecification@pi,
        lambda_tuning = misspecification@nu
      )
    )
  } else if (identical(model, "unknown_moment_validity")) {
    moments <- .unknown_moment_matrix(problem, theta0)
    r <- ncol(moments)
    stages <- list(
      initial = list(
        name = "initial",
        profile = "unknown_validity",
        start = "plan",
        initial_parameter = c(theta0, colMeans(moments)),
        initial_theta_source = "none",
        requires_transition = FALSE,
        xi_index = seq_len(r),
        xi_tuning = misspecification@pi,
        lambda_tuning = misspecification@nu
      ),
      adaptive = list(
        name = "adaptive",
        profile = "unknown_validity",
        start = "previous_stage",
        initial_parameter = NULL,
        initial_theta_source = "initial_stage",
        requires_transition = TRUE,
        xi_index = seq_len(r),
        xi_tuning = misspecification@pi,
        lambda_tuning = misspecification@nu
      )
    )
  } else {
    stop("Unsupported misspecification model in the stage planner.",
         call. = FALSE)
  }

  structure(
    list(
      model = model,
      theta_dimension = p,
      moment_dimension = r,
      statistical_stages = length(stages),
      transition_policy = stage_transition,
      stages = stages
    ),
    class = "HDELMisspecificationPlan"
  )
}

.fit_misspecification_stage <- function(
    problem, stage_specification, initial_parameter,
    initial_theta = NULL,
    misspecification = problem@misspecification,
    control = problem@control, solveropt = list(),
    scad_shape = 3.7, verbose = FALSE) {
  backend_options <- .as_legacy_solver_options(control, solveropt)
  profile <- stage_specification$profile

  fit <- if (identical(profile, "known_validity")) {
    known_validity_stage_solver(
      initial_parameter = initial_parameter,
      g_fun = .problem_moment_fun(problem),
      theta_dimension = length(problem@theta0),
      valid_moments = stage_specification$valid_moments %||%
        misspecification@correct_index,
      pi = stage_specification$xi_tuning,
      nu = stage_specification$lambda_tuning,
      penalize_theta = misspecification@penalize_theta,
      scad_shape = scad_shape,
      multiplier_scad_shape = scad_shape,
      opt_list = backend_options,
      verbose = verbose
    )
  } else if (identical(profile, "unknown_validity")) {
    unknown_validity_stage_solver(
      initial_parameter = initial_parameter,
      g_fun = .problem_moment_fun(problem),
      theta_dimension = length(problem@theta0),
      pi = stage_specification$xi_tuning,
      nu = stage_specification$lambda_tuning,
      tau = misspecification@tau,
      stage = stage_specification$name,
      initial_theta = initial_theta,
      adaptive_floor = misspecification@adaptive_floor,
      penalize_theta = misspecification@penalize_theta,
      scad_shape = scad_shape,
      opt_list = backend_options,
      verbose = verbose
    )
  } else {
    stop("Unsupported misspecification profile in the stage dispatcher.",
         call. = FALSE)
  }

  fit$diagnostics$control <- .control_summary(control)
  fit$diagnostics$stage_plan_name <- stage_specification$name
  fit$diagnostics$stage_plan_profile <- profile
  fit
}

.run_misspecification_plan <- function(
    plan, problem, misspecification = problem@misspecification,
    control = problem@control, solveropt = list(), scad_shape = 3.7,
    verbose = FALSE, stage_runner = .fit_misspecification_stage) {
  stage_names <- names(plan$stages)
  fits <- structure(vector("list", length(stage_names)), names = stage_names)
  transition_used <- FALSE
  blocked_stage <- NULL
  failed_stage <- NULL

  for (i in seq_along(plan$stages)) {
    stage_specification <- plan$stages[[i]]
    if (isTRUE(stage_specification$requires_transition)) {
      previous <- fits[[i - 1L]]
      eligible <- .misspec_stage_transition_eligible(
        previous, plan$transition_policy, problem, plan$moment_dimension,
        misspecification, control
      )
      if (!eligible) {
        blocked_stage <- stage_specification$name
        failed_stage <- plan$stages[[i - 1L]]$name
        break
      }
      if (!.misspec_stage_certified(previous)) {
        transition_used <- TRUE
        if (!identical(plan$transition_policy, "adaptive")) {
          warning(
            "The adaptive stage is using a balanced-approximate initial fit; ",
            "the final result will not be labelled strictly certified unless both ",
            "stages independently pass the strict gates.",
            call. = FALSE
          )
        }
      }
    }

    initial_parameter <- if (
      identical(stage_specification$start, "previous_stage")
    ) {
      as.numeric(fits[[i - 1L]]$theta)
    } else {
      as.numeric(stage_specification$initial_parameter)
    }
    initial_theta <- if (
      identical(stage_specification$initial_theta_source, "initial_stage")
    ) {
      as.numeric(fits[[1L]]$theta[seq_len(plan$theta_dimension)])
    } else {
      NULL
    }

    fits[[i]] <- stage_runner(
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

  list(
    plan = plan,
    stages = fits,
    completed = all(!vapply(fits, is.null, logical(1))),
    completed_stages = stage_names[!vapply(fits, is.null, logical(1))],
    failed_stage = failed_stage,
    blocked_stage = blocked_stage,
    transition_used = transition_used
  )
}
