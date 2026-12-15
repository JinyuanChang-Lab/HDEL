setClassUnion("listORNULL", c("list", "NULL"))
setClassUnion("MomentORNULL", c("Moment", "NULL"))
setClassUnion("elpriorORNULL", c("elprior", "NULL"))
setClassUnion("ELMisspecificationORNULL", c("ELMisspecification", "NULL"))

.validate_statistical_tuning <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || value < 0) {
    stop("[ELproblem] '", name,
         "' must be a finite, non-negative numeric scalar.", call. = FALSE)
  }
  as.numeric(value)
}

.problem_bound <- function(problem) attr(problem, "hdel_parameter_bound", exact = TRUE)
.bounded_methods <- c("PG", "MH", "MAMIS", "HMAMIS")

.rhs_bound_is_explicit <- function(prior) {
  explicit <- attr(prior, "hdel_rhs_bound_explicit", exact = TRUE)
  if (is.null(explicit)) prior@parameter_bound != 4 else isTRUE(explicit)
}

.default_problem_bound <- function(method, prior, control, solveropt) {
  if (!method %in% .bounded_methods) return(NULL)
  if (identical(method, "HMAMIS") && is(prior, "ELRHSPrior") &&
      .rhs_bound_is_explicit(prior)) return(NULL)
  options <- .as_legacy_solver_options(control, solveropt)
  if (!is.null(attr(options, "hdel_sampling_bounds", exact = TRUE)) ||
      is.finite(options$beta_bound)) return(NULL)
  100
}

.validate_problem_bound <- function(bound, method) {
  if (is.null(bound)) return(NULL)
  if (!is.numeric(bound) || length(bound) != 1L || !is.null(dim(bound)) ||
      !is.finite(bound) || bound <= 0) {
    stop("'parameter_bound' must be a positive finite scalar or NULL.", call. = FALSE)
  }
  if (!method %in% .bounded_methods) {
    stop("The model 'parameter_bound' is supported by PG, MH, MAMIS, and HMAMIS.",
         call. = FALSE)
  }
  as.numeric(bound)
}

.check_problem_start <- function(theta, bound, interior = TRUE) {
  if (!is.null(bound) && any(if (interior) abs(theta) >= bound else abs(theta) > bound)) {
    stop("The initial parameter must lie ", if (interior) "strictly " else "",
         "inside the model's parameter space (parameter_bound = ", bound, ").", call. = FALSE)
  }
}

.problem_domain_options <- function(options, bound) {
  if (is.null(bound)) return(options)
  legacy <- attr(options, "hdel_sampling_bounds", exact = TRUE)
  if ((!is.null(legacy) && any(legacy[, 1L] != -bound | legacy[, 2L] != bound)) ||
      (is.finite(options$beta_bound) &&
       (options$beta_bound != bound || options$beta_norm != "inf"))) {
    stop("Legacy sampling bounds conflict with the model's 'parameter_bound'.", call. = FALSE)
  }
  attr(options, "hdel_parameter_bound") <- bound
  attr(options, "hdel_sampling_bounds") <- NULL
  options$beta_bound <- bound
  options$beta_norm <- "inf"
  options
}

.problem_domain_prior <- function(prior, bound) {
  if (is.null(bound) || !is(prior, "ELRHSPrior")) return(prior)
  if (.rhs_bound_is_explicit(prior) && prior@parameter_bound != bound) {
    stop("The RHS prior boundary conflicts with the model's 'parameter_bound'.", call. = FALSE)
  }
  prior@parameter_bound <- bound
  prior
}

.validate_hmamis_prior <- function(prior, theta, required = TRUE) {
  if (is.null(prior) && !required) return(invisible(NULL))
  if (!is(prior, "ELRHSPrior")) {
    stop("HMAMIS requires Prior(family = 'rhs', dim = ..., s0 = ...).",
         call. = FALSE)
  }
  validObject(prior)
  if (prior_dim(prior) != length(theta)) {
    stop("The HMAMIS prior dimension must match the parameter dimension.",
         call. = FALSE)
  }
  if (any(abs(theta) >= prior@parameter_bound)) {
    stop("HMAMIS starting values must lie strictly inside the RHS prior box.",
         call. = FALSE)
  }
  invisible(prior)
}


#' @title Empirical Likelihood Problem
#' @description The `ELproblem` class combines a `Moment` model with an initial
#' parameter vector, the doubly penalized empirical likelihood tuning parameters,
#' a numerical method, and solver controls.
#' @details
#' The statistical criterion follows Chang, Tang and Wu (2018). The inner
#' Lagrange-multiplier problem is solved by an interior-point method. The outer
#' computation is selected with `method`: deterministic proximal-gradient
#' optimization with backtracking and complete stationarity diagnostics (`"PG"`),
#' legacy ADAM-based optimization (`"OPTIM"`),
#' Metropolis-Hastings MCMC (`"MH"`), MAMIS importance sampling (`"MAMIS"`),
#' high-dimensional multiple importance sampling (`"HMAMIS"`), or
#' misspecification-aware optimization (`"MISSPEC"`). At each parameter
#' evaluation, the multiplier problem uses the common interior-point kernel
#' directly for L1 penalties or inside the weighted-L1 majorization sequence
#' for the experimental SCAD multiplier penalty. This multiplier optimization
#' is internal to the outer fitting, inference, and testing procedures.
#' For the two-stage unknown-moment-validity estimator, the second stage
#' supplies the final estimates and determines convergence by default.
#' A valid first-stage inner solution and finite adaptive weights are
#' required. First-stage outer stationarity is not required.
#'
#' MH and MAMIS may use a `Prior` object containing either a
#' multivariate-normal specification or a user-supplied density function. A
#' `NULL` prior gives a constant prior factor on the configured parameter domain.
#' If explicitly using the legacy unbounded MH/MAMIS domain, use a proper
#' prior or ensure that the resulting target is integrable.
#' HMAMIS requires a regularized horseshoe `Prior(family = "rhs", dim = ..., s0 = ...)`
#' and a positive, explicitly supplied multiplier tuning value. Configure its
#' soft or hard proposal and support threshold through `SolverControl(hmamis = ...)`.
#' HMAMIS defaults to a zero initial parameter and accepts a user-supplied
#' `theta0` strictly inside the RHS box for either moment input. Neither
#' route applies automatic moment balancing. Student proposal centres use an
#' internal margin of 12.5 percent of the box half-width; the native route
#' records the pilot centre in `diagnostics(fit)$start$proposal_center`.
#' This neither changes the supplied start nor clamps the draws.
#' Sampling results distinguish successful computation from convergence
#' assessment: `"sampling-completed"` means the broad acceptance, weight, and
#' inner-failure diagnostics passed, not that a single MH chain has a formal
#' convergence certificate.
#' `solve()` returns an optimization, sampling, or misspecification result
#' object appropriate to the selected method. These classes inherit the common estimate, multiplier,
#' method, work-count, and path-or-draw representation from the virtual `ELresult`
#' class; the MH and MAMIS subclasses add an acceptance ratio and importance
#' weights, respectively.
#' Automatic start preparation has a package-internal maximum of three seconds.
#' When the parameter dimension is at least the sample size, automatic moment
#' balancing is skipped and the stored zero or user seed is retained. This
#' prevents a high-dimensional moment-balancing problem from constructing a
#' dense interpolating start before the penalized fit.
#' It returns immediately when preparation terminates earlier. If the ceiling is
#' reached during a numerical gradient, only a previously completed BFGS iterate
#' or line-search candidate can be returned; an incomplete coordinate probe is
#' never used as the parameter start. The time ceiling is not a user control.
#' @slot moment A `Moment` object representing the moment condition.
#' @slot theta0 A named numeric vector of initial parameter values.
#' @slot theta0_source Whether the stored seed was supplied by the user or
#'   generated as the default zero vector.
#' @slot start_strategy Either `"auto"`, which prepares a moment-balanced
#'   feasible start from the stored seed when the parameter dimension is below
#'   the sample size, or `"user"`, which uses the stored seed without
#'   adjustment.
#' @slot start_control Named numerical controls for automatic start preparation;
#'   the package-internal three-second time ceiling is not configurable here.
#' @slot method One of `"PG"`, `"OPTIM"`, `"MH"`, `"MAMIS"`, `"HMAMIS"`,
#'   or `"MISSPEC"`.
#' @slot tuning The multiplier penalty parameter, denoted by nu in the reference papers.
#'   For an explicit `Misspecification()` model this compatibility slot is
#'   synchronized with `misspecification@nu`.
#' @slot tau The parameter penalty, denoted by pi in the reference papers.
#'   For an explicit `Misspecification()` model this compatibility slot is
#'   synchronized with `misspecification@pi`; the separate threshold tau remains
#'   in the misspecification object.
#' @slot tuning_explicit Whether the multiplier tuning value was explicitly
#'   supplied when the problem was constructed. A fixed-tuning fit requires
#'   this value or an explicit `tuning` override in `psolve()`.
#' @slot tau_explicit Whether the parameter tuning value was explicitly
#'   supplied when the problem was constructed. Optimization fits require this
#'   value or an explicit `tau` override in `psolve()`.
#' @slot prior An `elprior` object or `NULL` for the sampling methods.
#' @slot control A `SolverControl` object shared by all estimation stages.
#' @slot penalty An `ELPenalty` object. SCAD is the default for correctly
#'   specified optimization.
#' @slot multiplier_penalty An `ELPenalty` object describing the inner
#'   multiplier penalty. L1 remains the default. `Penalty("SCAD")` activates
#'   the experimental two-SCAD profile for `method = "PG"`.
#' @slot solveropt A named list of interior-point, optimization, or sampling controls.
#'   For compatibility, these controls override the corresponding values
#'   from `control`. Prefer `SolverControl()` for new code.
#' @slot correct_index Positive integer indices used by the misspecification backend.
#' @slot misspecification An `ELMisspecification` object for an explicit
#'   paper-specific misspecification model, or `NULL` for other models and the
#'   legacy compatibility route.
#' @usage ELproblem(...)
#' @param moment A `Moment` object defining the estimating equations.
#' @param theta0 Optional finite parameter seed. When omitted, a zero vector is
#'   created from `parameter_dim` or `parameter_names`.
#' @param parameter_dim Optional parameter dimension used to construct the
#'   default zero seed when `theta0` is omitted.
#' @param parameter_names Optional distinct parameter names. Supplying names
#'   also determines the parameter dimension when `theta0` is omitted.
#' @param start_strategy With `NULL` (default), use a supplied `theta0`
#'   directly, or use automatic preparation from zero if `theta0` is
#'   omitted. Set `"auto"` explicitly to permit automatic preparation from
#'   a supplied value. Automatic moment balancing is skipped when the
#'   parameter dimension is at least the sample size. `"user"` uses the
#'   supplied value or the default zero vector directly.
#' @param start_control Named controls for automatic start preparation. The
#'   available fields are `max_iterations`, `relative_tolerance`, `ridge`,
#'   `balance_tolerance`, `improvement_tolerance`, and `jitter_scale`. Automatic
#'   preparation returns as soon as it terminates and otherwise uses an internal
#'   maximum of three seconds; this ceiling is not a user option.
#' @param method Computational method.
#' @param tuning Fixed multiplier tuning value.
#' @param tau Fixed parameter-penalty tuning value.
#' @param prior Optional `Prior()` specification for sampling methods.
#' @param control A `SolverControl` object.
#' @param penalty Parameter penalty; SCAD is the default.
#' @param multiplier_penalty Multiplier penalty; L1 is the default.
#' @param solveropt Named legacy backend overrides.
#' @param correct_index Legacy indices of known-valid moments.
#' @param misspecification Optional `Misspecification()` specification.
#' @param parameter_bound Positive half-width of the symmetric box for PG,
#'   MH, MAMIS, and HMAMIS; defaults to 100. A supplied start must be strictly
#'   inside the box, and the RHS prior uses the same box for HMAMIS. Existing
#'   explicit RHS or legacy sampling bounds are honored when this argument is
#'   omitted; conflicting bounds cannot be combined. Use `NULL` explicitly
#'   to retain the legacy method-specific domain.
#' @param ... Arguments passed to the `ELproblem` initialization method.
#'   Supply `moment` and specify the parameters with `theta0`, `parameter_dim`
#'   or `parameter_names`. Pass `stage_transition` and `verbose` to [psolve()].
#' @return An `ELproblem` object for [psolve()] or [tune()].
#' @md
#' @rdname ELproblem-class
#' @aliases solve,ELproblem-method
#' @aliases problem_multiplier_penalty problem_multiplier_penalty<-
#' @aliases problem_multiplier_penalty,ELproblem-method
#' @aliases problem_multiplier_penalty<-,ELproblem-method
#' @references
#' Chang, J., Tang, C. Y., & Wu, T. T. (2018). A new scope of penalized
#' empirical likelihood with high-dimensional estimating equations.
#' \emph{The Annals of Statistics}, \strong{46}, 3185--3216.
#' \doi{10.1214/17-AOS1655}.
#' @examples
#' \dontrun{
#' x <- rnorm(200)
#' g <- function(theta, x) {
#'   cbind(x - theta[1], (x - theta[1])^2 - theta[2])
#' }
#' moment <- Moment(g = g, x = x)
#' problem <- ELproblem(
#'   moment = moment,
#'   theta0 = c(mu = 0, sig2 = 1),
#'   method = "PG",
#'   tuning = 0.05,
#'   tau = 0.05
#' )
#' fit <- psolve(problem)
#' }
#'
#' @export
ELproblem <- setClass(
  "ELproblem",
  slots = list(
    moment        = "MomentORNULL",
    theta0        = "numericalORNULL",
    theta0_source = "character",
    start_strategy = "character",
    start_control = "list",
    method        = "character",
    tuning        = "numeric",
    tau           = "numeric",
    tuning_explicit = "logical",
    tau_explicit  = "logical",
    prior         = "elpriorORNULL",
    control       = "SolverControl",
    penalty       = "ELPenalty",
    multiplier_penalty = "ELPenalty",
    solveropt     = "listORNULL",
    correct_index = "integer",
    misspecification = "ELMisspecificationORNULL"
  ),
  prototype = list(
    moment        = NULL,
    theta0        = NULL,
    theta0_source = "unspecified",
    start_strategy = "auto",
    start_control = .default_start_control(),
    method        = "PG",
    tuning        = 0.1,
    tau           = 0.1,
    tuning_explicit = FALSE,
    tau_explicit  = FALSE,
    prior         = NULL,
    control       = SolverControl(),
    penalty       = Penalty(),
    multiplier_penalty = Penalty("L1"),
    solveropt     = list(),
    correct_index = integer(0),
    misspecification = NULL
  )
)

#' @rdname ELproblem-class
#' @param .Object An instance supplied automatically by the S4 constructor.
setMethod("initialize", "ELproblem", function(.Object,
                                              moment,
                                              theta0 = NULL,
                                              parameter_dim = NULL,
                                              parameter_names = NULL,
                                              start_strategy = NULL,
                                              start_control = list(),
                                              method = c("PG", "OPTIM", "MH", "MAMIS",
                                                         "MISSPEC", "HMAMIS"),
                                              tuning = 0.1,
                                              tau    = 0.1,
                                              prior = NULL,
                                              control = SolverControl(),
                                              penalty = Penalty(),
                                              multiplier_penalty = Penalty("L1"),
                                              solveropt = list(),
                                              correct_index = NULL,
                                              misspecification = NULL,
                                              parameter_bound = NULL,
                                              ...) {
  .check_dots(substitute(list(...)), "ELproblem")
  tuning_explicit <- !missing(tuning)
  tau_explicit <- !missing(tau)
  method <- match.arg(method)
  start_strategy <- match.arg(
    start_strategy, if (is.null(theta0)) c("auto", "user") else c("user", "auto")
  )
  if (!is(moment, "Moment"))
    stop("[ELproblem] 'moment' must be a Moment object.")
  if (!is(control, "SolverControl"))
    stop("[ELproblem] 'control' must be a SolverControl object.")
  if (!is(penalty, "ELPenalty"))
    stop("[ELproblem] 'penalty' must be an ELPenalty object.")
  if (!is(multiplier_penalty, "ELPenalty"))
    stop("[ELproblem] 'multiplier_penalty' must be an ELPenalty object.")
  .validate_legacy_penalty(method, penalty)
  .validate_multiplier_penalty(method, multiplier_penalty)
  if (!is.null(misspecification) && !is(misspecification, "ELMisspecification"))
    stop("[ELproblem] 'misspecification' must be an ELMisspecification object or NULL.")
  if (!is.null(misspecification) && !identical(method, "MISSPEC"))
    stop("[ELproblem] An explicit misspecification model requires method = 'MISSPEC'.")
  if (!is.null(misspecification) && !is.null(correct_index) && length(correct_index))
    stop("[ELproblem] Supply correct indices inside Misspecification(), not twice.")
  if (length(correct_index) && !identical(method, "MISSPEC") &&
      !identical(method, "HMAMIS")) {
    stop("[ELproblem] 'correct_index' is used only for MISSPEC.", call. = FALSE)
  }
  if (!is.null(prior) && !is(prior, "elprior")) {
    stop("[ELproblem] 'prior' must be a HDEL prior object or NULL.", call. = FALSE)
  }
  .assert_named_list(solveropt, "solveropt")
  tuning <- .validate_statistical_tuning(tuning, "tuning")
  tau <- .validate_statistical_tuning(tau, "tau")
  if (identical(method, "HMAMIS")) {
    if (tuning_explicit && tuning <= 0) {
      stop("HMAMIS requires a strictly positive 'tuning' value.", call. = FALSE)
    }
    if (tau_explicit || !missing(penalty) || length(solveropt) ||
        length(correct_index)) {
      stop("HMAMIS does not support outer penalties, legacy solver overrides, or misspecification indices.",
           call. = FALSE)
    }
  }
  if (length(solveropt)) .as_legacy_solver_options(control, solveropt)
  correct_index <- .validate_correct_index(correct_index, sort_index = FALSE)

  if (is.list(moment@g)) {
    formula_names <- .formula_list_names(moment@g, moment@data)
    labels <- if (!is.null(parameter_names)) parameter_names else names(theta0)
    if (is.null(labels) && (!is.null(theta0) || !is.null(parameter_dim))) {
      parameter_names <- formula_names
    } else if (!is.null(labels) && !.matching_theta_names(labels, formula_names)) {
      stop("[ELproblem] Formula-list parameters must name each inferred parameter exactly once.",
           call. = FALSE)
    }
  }
  if (.is_formula_moment(moment)) theta0 <- .order_named_theta(theta0, parameter_names)
  seed <- .validate_parameter_seed(
    theta0, parameter_dim = parameter_dim,
    parameter_names = parameter_names
  )
  theta0 <- seed$theta
  if (missing(parameter_bound)) {
    parameter_bound <- .default_problem_bound(method, prior, control, solveropt)
  }
  parameter_bound <- .validate_problem_bound(parameter_bound, method)
  .check_problem_start(theta0, parameter_bound)
  if (!is.null(parameter_bound)) {
    .problem_domain_options(.as_legacy_solver_options(control, solveropt), parameter_bound)
    prior <- .problem_domain_prior(prior, parameter_bound)
  }
  start_control <- .resolve_start_control(start_control)


  .Object@moment     <- moment
  .Object@theta0     <- theta0
  .Object@theta0_source <- seed$source
  .Object@start_strategy <- start_strategy
  .Object@start_control <- start_control
  .Object@method     <- method
  .Object@tuning     <- if (is.null(misspecification)) {
    tuning
  } else {
    misspecification@nu
  }
  .Object@tau        <- if (is.null(misspecification)) {
    tau
  } else {
    misspecification@pi
  }
  .Object@tuning_explicit <- tuning_explicit || !is.null(misspecification)
  .Object@tau_explicit <- tau_explicit || !is.null(misspecification)
  .Object@solveropt  <- solveropt
  .Object@prior      <- prior
  .Object@control    <- control
  .Object@penalty    <- penalty
  .Object@multiplier_penalty <- multiplier_penalty
  .Object@misspecification <- misspecification
  if (!is.null(misspecification)) {
    .Object@correct_index <- misspecification@correct_index
  } else {
    .Object@correct_index <- correct_index
  }
  .Object <- callNextMethod(.Object, ...)
  if (!is.null(parameter_bound)) attr(.Object, "hdel_parameter_bound") <- parameter_bound
  validObject(.Object)
  .Object
})


setValidity("ELproblem", function(object) {
  if (!is.numeric(object@theta0) || !length(object@theta0) ||
      anyNA(object@theta0) || any(!is.finite(object@theta0))) {
    return("theta0 must be a finite non-empty numeric vector.")
  }
  if (length(object@theta0_source) != 1L ||
      !object@theta0_source %in% c("user", "zero_default")) {
    return("theta0_source must identify a user or zero-default seed.")
  }
  domain_valid <- tryCatch({
    bound <- .validate_problem_bound(.problem_bound(object), object@method)
    .check_problem_start(object@theta0, bound)
    if (!is.null(bound)) {
      .problem_domain_options(.as_legacy_solver_options(object@control, object@solveropt), bound)
      .problem_domain_prior(object@prior, bound)
    }
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(domain_valid)) return(domain_valid)
  strategy_valid <- tryCatch({
    .validate_start_strategy(object@start_strategy)
    TRUE
  }, error = function(error) conditionMessage(error))
  if (!isTRUE(strategy_valid)) return(strategy_valid)
  control_valid <- tryCatch({
    .resolve_start_control(object@start_control)
    TRUE
  }, error = function(error) conditionMessage(error))
  if (!isTRUE(control_valid)) return(control_valid)
  if (length(object@tuning_explicit) != 1L || is.na(object@tuning_explicit) ||
      length(object@tau_explicit) != 1L || is.na(object@tau_explicit)) {
    return("tuning_explicit and tau_explicit must be non-missing logical scalars.")
  }
  multiplier_valid <- tryCatch({
    .validate_multiplier_penalty(object@method, object@multiplier_penalty)
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(multiplier_valid)) return(multiplier_valid)
  if (!is.null(object@prior) && is(object@prior, "elprior")) {
    if (length(object@theta0) != prior_dim(object@prior)) {
      return("The dimension of theta0 does not match the prior dimension.")
    }
  }
  if (identical(object@method, "HMAMIS")) {
    rhs_valid <- tryCatch({
      .validate_hmamis_prior(object@prior, object@theta0, required = FALSE)
      TRUE
    }, error = function(e) conditionMessage(e))
    if (!isTRUE(rhs_valid)) return(rhs_valid)
  } else if (is(object@prior, "ELRHSPrior")) {
    return("An RHS prior is available only for HMAMIS.")
  }
  if (object@method == "MISSPEC") {
    if (is.null(object@misspecification) && length(object@theta0) &&
        length(object@correct_index) < length(object@theta0)) {
      return("For MISSPEC, correct_index must contain at least length(theta0) entries.")
    }
    if (!is.null(object@misspecification) &&
        identical(object@misspecification@model, "known_valid_moments") &&
        !isTRUE(object@misspecification@penalize_theta) &&
        length(object@correct_index) < length(object@theta0)) {
      return(paste(
        "For the low-dimensional known-valid-moment model, correct_index must",
        "contain at least length(theta0) entries. The sparse high-dimensional",
        "theta profile uses penalize_theta = TRUE and does not impose this",
        "low-dimensional count condition."
      ))
    }
    if (length(object@correct_index)) {
      moment_dimension <- tryCatch({
        evaluated <- .problem_moment_fun(object)(object@theta0)
        if (!is.matrix(evaluated) || nrow(evaluated) == 0L ||
            ncol(evaluated) == 0L || any(!is.finite(evaluated))) {
          NA_integer_
        } else {
          ncol(evaluated)
        }
      }, error = function(e) NA_integer_)
      if (is.na(moment_dimension)) {
        return("The moment function must return a finite, non-empty matrix at theta0.")
      }
      if (max(object@correct_index) > moment_dimension) {
        return("correct_index contains an index larger than the moment dimension.")
      }
    }
  }
  TRUE
})

#' @rdname problem-prior
#' @export
setMethod("problem_prior", "ELproblem", function(object) object@prior)

#' @rdname problem-prior
#' @export
setReplaceMethod("problem_prior", "ELproblem",
                 function(object, value) {
                   if (!is.null(value) && !is(value, "elprior")) {
                     stop("[ELproblem] prior must be an 'elprior' object or NULL.")
                   }
                   if (!is.null(value) && length(object@theta0) != prior_dim(value)) {
                     stop("[ELproblem] Dimension mismatch: length(theta0) != prior_dim(prior).")
                   }
                   object@prior <- .problem_domain_prior(value, .problem_bound(object))
                   validObject(object)
                   object
                 }
)

#' @rdname problem-configuration
setMethod("solver_control", "ELproblem", function(object) object@control)

#' @rdname problem-configuration
setReplaceMethod("solver_control", "ELproblem", function(object, value) {
  if (!is(value, "SolverControl")) {
    stop("[ELproblem] solver control must be a SolverControl object.")
  }
  object@control <- value
  validObject(object)
  object
})

#' @rdname Penalty
setMethod("problem_penalty", "ELproblem", function(object) object@penalty)

#' @rdname Penalty
setReplaceMethod("problem_penalty", "ELproblem", function(object, value) {
  if (!is(value, "ELPenalty")) {
    stop("[ELproblem] penalty must be an ELPenalty object.")
  }
  object@penalty <- value
  validObject(object)
  object
})

setMethod("problem_multiplier_penalty", "ELproblem", function(object) {
  object@multiplier_penalty
})

setReplaceMethod("problem_multiplier_penalty", "ELproblem",
                 function(object, value) {
  if (!is(value, "ELPenalty")) {
    stop("[ELproblem] multiplier penalty must be an ELPenalty object.")
  }
  object@multiplier_penalty <- value
  validObject(object)
  object
})


`%||%` <- function(x, y) if (is.null(x)) y else x

.validate_single_sampling_seed <- function(seed) {
  if (is.null(seed)) return(NULL)
  if (length(seed) != 1L || !.is_integer_value(seed)) {
    stop("'seed' must be NULL or one positive integer.", call. = FALSE)
  }
  as.integer(seed)
}

.with_sampling_rng <- function(seed, expression) {
  seed <- .validate_single_sampling_seed(seed)
  kind <- RNGkind()
  supplied <- !is.null(seed)
  had_rng <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  caller_state <- if (had_rng) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    integer(0)
  }
  if (supplied) {
    on.exit({
      if (had_rng) {
        assign(".Random.seed", caller_state, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv,
                        inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }
  state_before <- if (exists(".Random.seed", envir = .GlobalEnv,
                             inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    integer(0)
  }
  value <- force(expression)
  state_after <- if (exists(".Random.seed", envir = .GlobalEnv,
                            inherits = FALSE)) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else {
    integer(0)
  }
  list(
    value = value,
    provenance = list(
      rng_kind = unname(kind),
      seed_supplied = supplied,
      seed = if (supplied) seed else NA_integer_,
      state_before = state_before,
      state_after = state_after,
      exact_state_recorded = length(state_before) > 0L
    )
  )
}

.attach_sampling_rng <- function(result, provenance) {
  result@diagnostics$rng <- provenance
  result
}


setMethod("psolve", "ELproblem", function(object, theta0 = NULL, method = NULL,
                                          tuning = NULL, tau = NULL, prior = NULL, correct_index = NULL,
                                          misspecification = NULL,
                                          stage_transition = NULL,
                                          control = NULL, penalty = NULL,
                                          multiplier_penalty = NULL,
                                          start_strategy = NULL,
                                          start_control = NULL,
                                          .prepared_start = NULL,
                                          solveropt = NULL,
                                          verbose = FALSE,
                                          seed = NULL, ...) {
  .check_dots(substitute(list(...)), "psolve")
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("[psolve] 'verbose' must be TRUE or FALSE.", call. = FALSE)
  }
  tuning_override <- !is.null(tuning)
  tau_override <- !is.null(tau)
  penalty_override <- !is.null(penalty)
  prior_override <- !is.null(prior)
  index_override <- !is.null(correct_index)
  theta_override <- !is.null(theta0)
  g_fun <- .problem_moment_fun(object)
  if(is.null(theta0))
    theta0  <- object@theta0
  if(is.null(method))
    method <- object@method
  if(is.null(tuning))
    tuning <- object@tuning
  if(is.null(tau))
    tau <- object@tau
  tuning <- .validate_statistical_tuning(tuning, "tuning")
  tau <- .validate_statistical_tuning(tau, "tau")
  if(is.null(control))
    control <- object@control
  if (!is(control, "SolverControl"))
    stop("[psolve] 'control' must be a SolverControl object.")
  if(is.null(penalty))
    penalty <- object@penalty
  if (!is(penalty, "ELPenalty"))
    stop("[psolve] 'penalty' must be an ELPenalty object.")
  if(is.null(multiplier_penalty))
    multiplier_penalty <- object@multiplier_penalty
  if (!is(multiplier_penalty, "ELPenalty"))
    stop("[psolve] 'multiplier_penalty' must be an ELPenalty object.")
  if(is.null(solveropt))
    solveropt <- object@solveropt %||% list()
  .assert_named_list(solveropt, "solveropt")
  if(is.null(prior)){
    prior   <- object@prior %||% NULL
  }
  if (!is.null(prior) && !is(prior, "elprior")) {
    stop("[psolve] 'prior' must be a HDEL prior object or NULL.", call. = FALSE)
  }
  if(is.null(correct_index)){
    correct_index <- object@correct_index %||% NULL
  }
  if (is.null(misspecification)) {
    misspecification <- object@misspecification
  }
  if (!is.null(misspecification) && !is(misspecification, "ELMisspecification")) {
    stop("[psolve] 'misspecification' must be an ELMisspecification object or NULL.")
  }

  method <- match.arg(method, c("MH", "MAMIS", "PG", "OPTIM", "MISSPEC", "HMAMIS"))
  parameter_bound <- .validate_problem_bound(.problem_bound(object), method)
  if (!is.null(seed) && !method %in% c("MH", "MAMIS", "HMAMIS")) {
    stop("[psolve] 'seed' is available only for MH and MAMIS fits or for HMAMIS.",
         call. = FALSE)
  }
  seed <- .validate_single_sampling_seed(seed)
  if (method %in% c("MH", "MAMIS") && (tau_override || penalty_override)) {
    stop("[psolve] 'tau' and 'penalty' are optimization options, not sampling options.",
         call. = FALSE)
  }
  if (method %in% c("PG", "OPTIM", "MISSPEC") && prior_override) {
    stop("[psolve] 'prior' is used only by sampling methods.", call. = FALSE)
  }
  if (is.null(start_strategy)) {
    start_strategy <- if (theta_override) "user" else object@start_strategy
  }
  start_strategy <- .validate_start_strategy(start_strategy)
  if (is.null(start_control)) {
    start_control <- object@start_control
  } else {
    start_control <- .resolve_start_control(start_control, object@start_control)
  }
  if (identical(method, "HMAMIS")) {
    if ((!tuning_override && !isTRUE(object@tuning_explicit)) || tuning <= 0) {
      stop("[psolve] HMAMIS requires an explicitly supplied positive 'tuning'.",
           call. = FALSE)
    }
    if (tau_override || isTRUE(object@tau_explicit) || penalty_override ||
        length(solveropt) || length(correct_index) || !is.null(misspecification) ||
        (!is.null(stage_transition) && !identical(stage_transition, "strict")) ||
        !is.null(.prepared_start)) {
      stop("[psolve] HMAMIS does not support optimization or misspecification overrides.",
           call. = FALSE)
    }
    if (!identical(multiplier_penalty@type, "L1")) {
      stop("[psolve] HMAMIS requires an L1 multiplier penalty.", call. = FALSE)
    }
    if (.is_formula_moment(object@moment)) {
      theta0 <- .order_named_theta(theta0, names(object@theta0))
    }
    theta0 <- .validate_parameter_seed(
      theta0, parameter_dim = length(object@theta0),
      parameter_names = names(object@theta0)
    )$theta
    .check_problem_start(theta0, parameter_bound)
    prior <- .problem_domain_prior(prior, parameter_bound)
    if (!is.null(parameter_bound)) {
      .problem_domain_options(.as_legacy_solver_options(control, solveropt), parameter_bound)
      # Drop equivalent legacy constraints after checking for conflicts.
      control@sampling$bounds <- NULL
      control@sampling$parameter_bound <- Inf
      control@sampling$parameter_norm <- "inf"
    }
    .validate_hmamis_prior(prior, theta0)
    if (theta_override) object@theta0_source <- "user"
    return(.fit_hmamis(
      object = object, theta0 = theta0, tuning = tuning, prior = prior,
      control = control, seed = seed, start_strategy = start_strategy,
      start_control = start_control, solveropt = solveropt, verbose = verbose
    ))
  }
  if (is(prior, "ELRHSPrior")) {
    stop("[psolve] An RHS prior is available only for HMAMIS.", call. = FALSE)
  }
  stage_transition <- .resolve_stage_transition(
    method, misspecification, stage_transition
  )
  if (length(correct_index) && !identical(method, "MISSPEC")) {
    stop("[psolve] 'correct_index' is used only for MISSPEC.", call. = FALSE)
  }
  if (!is.null(misspecification)) {
    if (!identical(method, "MISSPEC")) {
      stop("[psolve] An explicit misspecification model requires method = 'MISSPEC'.")
    }
    if (tuning_override || tau_override || (index_override && length(correct_index))) {
      stop("[psolve] Supply the misspecification tuning values and indices inside Misspecification().",
           call. = FALSE)
    }
    tuning <- misspecification@nu
    tau <- misspecification@pi
    correct_index <- misspecification@correct_index
  } else if (identical(method, "MISSPEC")) {
    correct_index <- .validate_correct_index(correct_index, sort_index = FALSE)
    if (length(correct_index) < length(object@theta0)) {
      stop("[psolve] Legacy MISSPEC requires at least length(theta0) correct indices.",
           call. = FALSE)
    }
  }
  if (is.null(misspecification)) {
    if (!tuning_override && !isTRUE(object@tuning_explicit)) {
      stop(
        "[psolve] Supply a fixed multiplier tuning value through 'tuning', ",
        "or construct ELproblem() with an explicit tuning value. Use tune() ",
        "for data-driven grid selection.",
        call. = FALSE
      )
    }
    if (method %in% c("PG", "OPTIM", "MISSPEC") &&
        !tau_override && !isTRUE(object@tau_explicit)) {
      stop(
        "[psolve] Supply a fixed parameter tuning value through 'tau', or ",
        "construct ELproblem() with an explicit tau value. Use tune() for ",
        "data-driven grid selection.",
        call. = FALSE
      )
    }
  }
  .validate_legacy_penalty(method, penalty)
  .validate_multiplier_penalty(method, multiplier_penalty)
  .validate_misspecification_fit(misspecification, penalty, multiplier_penalty)
  if (!is.null(prior) && method %in% c("MH", "MAMIS") &&
      prior_dim(prior) != length(object@theta0)) {
    stop("[psolve] The prior dimension must match the parameter dimension.",
         call. = FALSE)
  }
  backend_options <- .problem_domain_options(
    .as_legacy_solver_options(control, solveropt), parameter_bound
  )
  if (identical(method, "MAMIS")) {
    if ("mamis_batch_workers" %in% names(solveropt)) {
      stop("[psolve] Set MAMIS workers with SolverControl(parallel = ...).",
           call. = FALSE)
    }
    .validate_batch_total(backend_options$K_iter, backend_options$nk0,
                          backend_options$nk_step, "MAMIS")
  }
  preparation <- if (is.null(.prepared_start)) {
    .prepare_problem_start(
      object, theta0, strategy = start_strategy,
      start_control = start_control, method = method,
      solver_control = control,
      seed_source = if (theta_override) "psolve_override" else
        object@theta0_source,
      sampling_options = backend_options
    )
  } else {
    .prepared_start
  }
  if (!is.list(preparation) || !is.numeric(preparation$value) ||
      length(preparation$value) != length(object@theta0) ||
      any(!is.finite(preparation$value)) ||
      !is.list(preparation$diagnostics)) {
    stop("[psolve] Invalid internally prepared start.", call. = FALSE)
  }
  theta0 <- preparation$value
  .check_problem_start(theta0, parameter_bound, interior = FALSE)
  attach_fit <- function(result) {
    optimization <- method %in% c("PG", "OPTIM", "MISSPEC")
    result <- .attach_start_diagnostics(result, preparation)
    .attach_fit_configuration(
      result, object, tuning, tau = if (optimization) tau,
      penalty = if (optimization) penalty,
      multiplier_penalty = multiplier_penalty,
      misspecification = misspecification, correct_index = correct_index,
      anchor = preparation$diagnostics$moment_anchor %||% preparation$diagnostics$seed,
      snapshot = preparation$moment_snapshot
    )
  }
  pg_gradient <- NULL
  if (identical(method, "PG")) {
    attr(backend_options, "hdel_pg_linear_gradient") <- NULL
    pg_gradient <- .pg_linear_gradient_plan(
      control, object, multiplier_penalty@type, backend_options, verbose,
      prepared = !is.null(.prepared_start)
    )
    if (pg_gradient$planned_workers > 1L) {
      model <- object@moment@x
      attr(backend_options, "hdel_pg_linear_gradient") <- list(
        U = model$U, V = model$V, y = model$y,
        workers = pg_gradient$planned_workers
      )
    }
  }
  mamis_batch <- NULL
  if (identical(method, "MAMIS")) {
    mamis_batch <- .mamis_single_batch_plan(
      control, object, prior, tuning, backend_options, verbose,
      prepared = !is.null(.prepared_start)
    )
    # Public controls set worker budgets; nested fits use one inner worker.
    backend_options$mamis_batch_workers <- mamis_batch$planned_workers
  }

  if (identical(method, "MISSPEC") && !is.null(misspecification)) {
    if (identical(misspecification@model, "unknown_moment_validity")) {
      result <- .solve_unknown_validity(
        object, theta0, misspecification, control, penalty,
        multiplier_penalty,
        solveropt = solveropt, verbose = verbose,
        stage_transition = stage_transition
      )
      return(attach_fit(result))
    }
    result <- .solve_known_validity(
      object, theta0, misspecification, control, penalty,
      multiplier_penalty, solveropt = solveropt, verbose = verbose
    )
    return(attach_fit(result))
  }

  adapter <- .profile_adapter(method, penalty, misspecification, multiplier_penalty)
  if (identical(method, "OPTIM")) {
    attr(backend_options, "hdel_optim_exact_start") <-
      identical(preparation$diagnostics$requested_strategy, "user")
  }
  solve_backend <- function() {
    beta_solver(beta0         = theta0,
                g_fun         = g_fun,
                nu            = tuning,
                tau           = tau,
                opt_list      = backend_options,
                prior_conf    = prior,
                method        = method,
                verbose       = verbose,
                correct_index = correct_index,
                multiplier_penalty = multiplier_penalty@type,
                multiplier_scad_shape = multiplier_penalty@a)
  }
  sampling_rng <- NULL
  if (method %in% c("MH", "MAMIS")) {
    sampled <- .with_sampling_rng(seed, solve_backend())
    cpp_out <- sampled$value
    sampling_rng <- sampled$provenance
  } else {
    cpp_out <- solve_backend()
  }

  if (!is.null(pg_gradient)) {
    native <- cpp_out$diagnostics$pg_linear_gradient_native
    pg_gradient$used_workers <- if (is.null(native)) 1L else native$used_workers
    pg_gradient$backend <- if (pg_gradient$used_workers > 1L) "openmp" else "serial"
    pg_gradient$gradient_attempts <- native$gradient_attempts %||% 0
    pg_gradient$parallel_gradients <- native$parallel_gradients %||% 0
    pg_gradient$fallback_gradients <- native$fallback_gradients %||% 0
    pg_gradient$bitwise_preflight_passed <- isTRUE(native$bitwise_preflight_passed)
    if (!is.null(native)) pg_gradient$reason <- native$reason
    cpp_out$diagnostics$pg_linear_gradient_native <- NULL
    cpp_out$diagnostics$pg_linear_gradient_execution <- pg_gradient
  }
  if (!is.null(mamis_batch)) {
    by_stage <- as.integer(cpp_out$diagnostics$mamis_batch_workers)
    used <- as.integer(max(1L, by_stage))
    mamis_batch$used_workers <- used
    mamis_batch$stage_workers <- by_stage
    mamis_batch$backend <- if (used > 1L) "openmp" else "serial"
    if (used == 1L && mamis_batch$planned_workers > 1L) {
      mamis_batch$reason <- cpp_out$diagnostics$mamis_batch_skip_reason %||%
        "no_parallel_team_used"
    }
    cpp_out$diagnostics$mamis_batch_workers <- NULL
    cpp_out$diagnostics$mamis_batch_skip_reason <- NULL
    cpp_out$diagnostics$mamis_batch_execution <- mamis_batch
  }
  result <- make_ELresult(cpp_out, control = control, adapter = adapter)
  parameter_names <- names(theta0)
  if (!is.null(parameter_names) &&
      length(parameter_names) == length(result@theta) &&
      all(nzchar(parameter_names))) {
    names(result@theta) <- parameter_names
    if (nrow(result@theta_draws) == length(parameter_names)) {
      rownames(result@theta_draws) <- parameter_names
    }
  }
  result <- attach_fit(result)
  if (!is.null(sampling_rng)) {
    result <- .attach_sampling_rng(result, sampling_rng)
  }
  result
})

#' @export
setMethod("solve", signature(a = "ELproblem", b = "ANY"), function(a, b = NULL,  ...) {
  if (missing(b)){
    psolve(a, ...)
  } else
    psolve(a, theta0 = b, ...)
})

setMethod("solve_lam", "ELproblem", function(object, theta = NULL, control = NULL,
                                               solveropt = list(), verbose = FALSE, ...) {
  .check_dots(substitute(list(...)), "solve_lam")
  if (!identical(object@multiplier_penalty@type, "L1")) {
    stop(
      "[solve_lam] This legacy interface supports only the L1 multiplier ",
      "penalty. Use psolve() for the SCAD multiplier profile."
    )
  }
  if (!isTRUE(object@tuning_explicit)) {
    stop(
      "[solve_lam] Construct ELproblem() with an explicit multiplier tuning value.",
      call. = FALSE
    )
  }
  g_fun <- .problem_moment_fun(object)
  if(is.null(theta)) theta  <- object@theta0
  if (.is_formula_moment(object@moment)) {
    theta <- .order_named_theta(theta, names(object@theta0))
  }
  tuning <- object@tuning
  if (is.null(control)) control <- object@control
  if (!is(control, "SolverControl"))
    stop("[solve_lam] 'control' must be a SolverControl object.")
  base_opts <- object@solveropt %||% list()
  .assert_named_list(solveropt, "solveropt")
  ctrl_opts <- .as_legacy_solver_options(
    control, modifyList(base_opts, solveropt, keep.null = TRUE)
  )


  cpp_out <- lam_solve(theta,
                       g_fun,
                       tuning,
                       ctrl_opts,
                       verbose)
  make_ELresultLAM(cpp_out)
})

setMethod("show", "ELproblem", function(object) {
  cat("ELproblem\n",
      "---------\n", sep = "")

  k <- length(object@theta0)
  cat("theta length      :", k, "\n")
  cat("theta seed source :", object@theta0_source, "\n")
  cat("start strategy    :", object@start_strategy, "\n")
  cat("method            :", object@method, "\n")
  cat("accuracy preset   :", object@control@accuracy, "\n")
  cat("penalty           :", object@penalty@label, "\n")
  cat("multiplier penalty:", object@multiplier_penalty@label, "\n")
  cat("fixed tuning      :",
      if (object@tuning_explicit) format(object@tuning) else "not supplied", "\n")
  if (object@method %in% c("PG", "OPTIM", "MISSPEC")) {
    cat("fixed pi          :",
        if (object@tau_explicit) format(object@tau) else "not supplied", "\n")
  }
  if (!is.null(object@misspecification)) {
    cat("misspecification :", object@misspecification@model, "\n")
  }

  m <- NA_integer_
  m <- tryCatch({
    g_val <- .problem_moment_fun(object)(object@theta0)
    if (is.matrix(g_val)) ncol(g_val) else length(g_val)
  }, error = function(e) NA_integer_)
  cat("moment dimension (r):", m, "\n")
  if (length(object@solveropt)) {
    arg_str <- paste(sprintf("%s=%s", names(object@solveropt), unlist(object@solveropt)),
                     collapse = ", ")
    cat("legacy overrides  :", arg_str, "\n")
  } else {
    cat("legacy overrides  : none\n")
  }
  if (!is.null(object@prior)){
    cat(class(object@prior))
  }
})

make_ELresult <- function(lst, control = NULL, adapter = NULL) {
  stopifnot(is.list(lst), !is.null(lst$method))
  contract <- .result_contract(lst, lst$method, control, adapter)

  if (lst$method == "MH") {
    return(new("ELresultMH",
        theta = drop(lst$beta_est),
        method = lst$method,
        niter = as.integer(lst$niter),
        lambda = drop(lst$lambda),
        theta_draws = lst$beta_draws,
        accept_rio = lst$accept_rio,
        status = contract$status,
        converged = contract$converged,
        diagnostics = contract$diagnostics))
  }
  if (lst$method == "MAMIS"){
    return(new("ELresultMAMIS",
        theta = drop(lst$beta_est),
        method = lst$method,
        weights = drop(lst$weights),
        log_weights = drop(lst$log_weights %||% numeric(0)),
        lambda = drop(lst$lambda),
        theta_draws = lst$beta_draws,
        niter = as.integer(lst$niter %||% 0L),
        status = contract$status,
        converged = contract$converged,
        diagnostics = contract$diagnostics))
  }
  if (lst$method %in% c("OPTIM", "PG")){
    return(new("ELresultOPTIM",
        theta = drop(lst$theta),
        method = lst$method,
        losses = drop(lst$val_iter),
        lambda = drop(lst$lambda),
        theta_draws = lst$theta_iter,
        converged = contract$converged,
        status = contract$status,
        diagnostics = contract$diagnostics,
        niter = as.integer(lst$niter %||% lst$niters %||% 0L)))
  }
  if (lst$method == "MISSPEC"){
    xi_vals <- drop(lst$xi %||% numeric(0))
    B_path <- lst$B_iter %||% matrix(numeric(0), 0, 0)
    val_path <- drop(lst$val_iter %||% numeric(0))
    correct_idx <- as.integer(lst$correct_index %||% integer(0))
    mis_idx <- as.integer(lst$mis_index %||% integer(0))
    known_valid_idx <- as.integer(
      lst$known_valid_index %||%
        contract$diagnostics$known_valid_index %||% integer(0)
    )
    uncertain_idx <- as.integer(
      lst$uncertain_index %||%
        contract$diagnostics$uncertain_index %||% integer(0)
    )
    selected_valid_idx <- as.integer(
      lst$selected_valid_index %||%
        contract$diagnostics$selected_valid_index %||% correct_idx
    )
    selected_invalid_idx <- as.integer(
      lst$selected_invalid_index %||%
        contract$diagnostics$selected_invalid_index %||% mis_idx
    )
    xi_idx <- as.integer(
      lst$xi_index %||% contract$diagnostics$xi_index %||%
        if (length(xi_vals)) seq_along(xi_vals) else integer(0)
    )
    return(new("ELresultMISSPEC",
        theta = drop(lst$theta),
        method = lst$method,
        lambda = drop(lst$lambda),
        theta_draws = B_path,
        xi = xi_vals,
        B_path = B_path,
        val_iter = val_path,
        stages = lst$stages %||% list(),
        correct_index = correct_idx,
        mis_index = mis_idx,
        known_valid_index = known_valid_idx,
        uncertain_index = uncertain_idx,
        selected_valid_index = selected_valid_idx,
        selected_invalid_index = selected_invalid_idx,
        xi_index = xi_idx,
        niter = as.integer(lst$niter %||% 0L),
        status = contract$status,
        converged = contract$converged,
        diagnostics = contract$diagnostics))
  }
  else{stop("Unknown method: ", lst$method)}
}

make_ELresultLAM <- function(lst) {
  stopifnot(is.list(lst))
  converged <- as.logical(lst$converge %||% FALSE)
  new("ELresultLAM",
      theta  = drop(lst$beta),
      lambda = drop(lst$lambda),
      method     = lst$method,
      converge = converged,
      converged = converged,
      status = if (isTRUE(converged)) "converged" else "not_converged",
      diagnostics = list(
        contract_version = "1.0",
        method = lst$method,
        status = if (isTRUE(converged)) "converged" else "not_converged",
        converged = converged
      ),
      niter      = as.integer(lst$niter %||% 0L))
}
