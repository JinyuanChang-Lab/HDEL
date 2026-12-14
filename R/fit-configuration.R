# Keep fingerprints, not the model closure or its observations, with the fit.
.fit_moment_identity <- function(moment) {
  attr(moment@moment_fun, "hdel_model_id", exact = TRUE)
}

.fit_moment_digest <- function(moments) {
  path <- tempfile("hdel-moment-digest-")
  on.exit(unlink(path), add = TRUE)
  saveRDS(moments, path, version = 2L, compress = FALSE)
  hash <- unname(tools::md5sum(path))
  if (length(hash) != 1L || is.na(hash)) {
    stop("Could not record the fit's moment matrix checksum.", call. = FALSE)
  }
  hash
}

.fit_moment_snapshot <- function(moments) {
  list(dimension = dim(moments), checksum = .fit_moment_digest(moments))
}

.fit_fixed_design <- function(moment) {
  fun <- moment@moment_fun
  if (!is.function(fun)) return(NULL)
  env <- environment(fun)
  if (is.null(env) || identical(env, emptyenv()) ||
      !identical(parent.env(env), asNamespace("HDEL"))) return(NULL)
  local_design <- function(fields) {
    if (!all(vapply(fields, function(name) {
      exists(name, env, inherits = FALSE) && !bindingIsActive(name, env)
    }, logical(1)))) return(NULL)
    mget(fields, env, inherits = FALSE)
  }
  if (inherits(moment@g, "formula") &&
      identical(body(fun), quote(.regression_formula_moments(theta, X, Z, y, default_names)))) {
    design <- local_design(c("X", "Z", "y", "default_names"))
    if (!is.null(design)) return(.fit_moment_digest(list(type = "formula", design = design)))
  }
  fixed_builtin <- (identical(moment@g, .builtin_moment_values) &&
                       inherits(moment@x, "HDELHMAMISModelData")) ||
    (identical(moment@g, .mean_moment_values) && inherits(moment@x, "HDELMeanMomentData"))
  if (fixed_builtin &&
      identical(body(fun), quote(g(theta, self@x)))) {
    binding <- local_design(c("g", "self"))
    if (!is.null(binding) && is(binding$self, "Moment") && identical(binding$g, moment@g) &&
        identical(binding$self@x, moment@x)) {
      return(.fit_moment_digest(moment@x))
    }
  }
  NULL
}

.fit_moment_probes <- function(problem, theta, anchor, dimension) {
  if (!length(theta) || any(!is.finite(theta))) return(list())
  g <- .problem_moment_fun(problem)
  shift <- 1e-4 * pmax(1, abs(theta)) * rep_len(c(1, -1), length(theta))
  same_point <- function(x, y) identical(as.numeric(x), as.numeric(y))
  bound <- .problem_bound(problem)
  checked <- list()
  for (point in list(theta, theta + shift, theta - shift)) {
    if (!is.null(bound)) point[] <- pmin(bound, pmax(-bound, point))
    if (same_point(point, anchor) || any(!is.finite(point)) ||
        (!is.null(bound) && any(vapply(checked, function(x) same_point(point, x$theta), FALSE)))) next
    evaluated <- tryCatch(suppressWarnings(g(point)), error = function(e) NULL)
    if (!identical(dim(evaluated), dimension) ||
        !is.numeric(evaluated) || any(!is.finite(evaluated))) next
    checked[[length(checked) + 1L]] <- c(list(theta = point), .fit_moment_snapshot(evaluated))
    if (length(checked) == 2L) break
  }
  checked
}

.attach_fit_configuration <- function(result, problem, tuning, tau = NULL,
                                      penalty = NULL, multiplier_penalty,
                                      misspecification = NULL,
                                      correct_index = integer(0L),
                                      anchor = NULL, snapshot = NULL) {
  method <- result@method
  stage_tuning <- result@diagnostics$stage_tuning
  model <- result@diagnostics$model %||%
    result@diagnostics$profile$model %||% "sampling_based"
  known <- as.integer(correct_index)
  xi_index <- integer(0L)
  xi_tuning <- NULL
  weight_floor <- NULL
  if (is(result, "ELresultMISSPEC")) {
    xi_index <- result@xi_index
    if (!is.null(misspecification)) {
      known <- result@known_valid_index
      model <- misspecification@model
      xi_tuning <- tau
      tau <- if (isTRUE(misspecification@penalize_theta)) xi_tuning else NULL
      if (identical(model, "known_valid_moments")) {
        # The paper profile fixes SCAD on uncertain multipliers.
        multiplier_penalty <- penalty
      } else {
        weight_floor <- misspecification@tau
        terminal <- if (identical(
          result@diagnostics$statistical_completion, "two-stage"
        )) "adaptive" else "initial"
        tuning <- stage_tuning[[terminal]]$nu
        xi_tuning <- stage_tuning[[terminal]]$pi
      }
    }
  }
  design <- NULL
  probes <- list()
  if (method %in% c("PG", "OPTIM", "MISSPEC")) {
    design <- .fit_fixed_design(problem@moment)
    if (is.null(design) && !is.null(snapshot$dimension)) {
      probes <- .fit_moment_probes(problem, result@theta, anchor, snapshot$dimension)
    }
  }
  result@diagnostics$fit_configuration <- list(
    version = 2L,
    method = method,
    model = model,
    parameter_names = names(result@theta),
    parameter_dimension = length(result@theta),
    lambda_tuning = tuning,
    theta_tuning = tau,
    xi_tuning = xi_tuning,
    weight_floor = weight_floor,
    parameter_penalty = if (is.null(penalty)) NULL else .penalty_summary(penalty),
    multiplier_penalty = .penalty_summary(multiplier_penalty),
    stage_tuning = stage_tuning,
    known_valid_index = known,
    xi_index = xi_index,
    moment = c(list(id = .fit_moment_identity(problem@moment), anchor = anchor),
               snapshot, list(design = design, probes = probes))
  )
  bound <- .problem_bound(problem)
  if (!is.null(bound)) {
    result@diagnostics$fit_configuration$parameter_bound <- bound
    result@diagnostics$parameter_domain <- list(
      lower = -bound, upper = bound,
      boundary_coordinates = which(abs(result@theta) == bound),
      minimum_boundary_distance = min(bound - abs(result@theta))
    )
  }
  result
}

.check_fit_configuration <- function(fit, problem, caller) {
  configuration <- fit@diagnostics$fit_configuration
  fail <- function(message) stop(paste0("[", caller, "] ", message), call. = FALSE)
  if (!identical(configuration$parameter_bound, .problem_bound(problem))) {
    fail("The problem's 'parameter_bound' differs from the fitted parameter space; refit first.")
  }
  legacy <- is.null(configuration$version) || configuration$version < 2L
  if (legacy && is.list(problem@moment@g) &&
      !identical(names(problem@theta0), .formula_list_names(problem@moment@g, problem@moment@data))) {
    fail("The legacy formula-list fit may have used a different parameter order; refit before inference.")
  }
  # Fits without a recorded configuration cannot be verified.
  if (is.null(configuration)) {
    return(list(status = "legacy_unverified", configuration = NULL))
  }
  if (length(problem@theta0) != configuration$parameter_dimension ||
      !identical(names(problem@theta0), configuration$parameter_names)) {
    fail("The problem's parameter names or order differ from the fitted parameters.")
  }
  moment <- configuration$moment
  has_identity <- !is.null(moment$id)
  if (has_identity && !identical(moment$id, .fit_moment_identity(problem@moment))) {
    fail("Supply an ELproblem using the same Moment object as the fitted model.")
  }
  g <- .problem_moment_fun(problem)
  check_snapshot <- function(point, snapshot) {
    current <- tryCatch(
      g(point),
      error = function(condition) {
        fail(paste("Cannot verify the fitted moment matrix:", conditionMessage(condition)))
      }
    )
    if (!identical(dim(current), snapshot$dimension) ||
        !identical(.fit_moment_digest(current), snapshot$checksum)) {
      fail("The fitted moment matrix has changed; refit using the current data and moment function.")
    }
  }
  if (!is.null(moment$checksum)) check_snapshot(moment$anchor, moment)
  if (!legacy && !is.null(moment$design) &&
      !identical(.fit_fixed_design(problem@moment), moment$design)) {
    fail("The fitted moment design has changed; refit using the current data and moment function.")
  }
  if (!legacy) {
    for (probe in moment$probes) check_snapshot(probe$theta, probe)
  }
  status <- if (legacy && !is.null(moment$checksum)) {
    "legacy_anchor_only"
  } else if (!legacy && !is.null(moment$design)) {
    "design_verified"
  } else if (!legacy && length(moment$probes)) {
    "probes_verified"
  } else if (!is.null(moment$checksum)) {
    "anchor_only"
  } else if (has_identity) "identity_only" else "unverified"
  list(status = status, configuration = configuration)
}
