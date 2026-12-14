#' @exportClass ELinference
setClass("ELinference",
         slots = list(
           ci    = "matrix",
           index = "integer",
           alpha = "numeric",
           zeta  = "numeric",
           misspecification = "logical",
           status = "character",
           diagnostics = "list"
         ),
         prototype = list(
           ci    = matrix(numeric(0), 0L, 2L),
           index = integer(0),
           alpha = numeric(0),
           zeta  = numeric(0),
           misspecification = FALSE,
           status = "not_assessed",
           diagnostics = list()
         ))

setMethod("show", "ELinference", function(object) {
  cat("Empirical Likelihood Inference\n",
      "------------------------------\n", sep = "")
  cat("alpha :", format(object@alpha), "\n")
  cat("zeta  :", format(object@zeta), "\n")
  cat("misspecification :", object@misspecification, "\n")
  cat("status :", object@status, "\n")
  construction <- object@diagnostics$interval_construction %||% "not recorded"
  cat("construction :", construction, "\n")
  if (nrow(object@ci) == 0) {
    cat("No intervals computed.\n")
    return(invisible(object))
  }
  cat("Confidence intervals:\n")
  print(object@ci)
  invisible(object)
})

.inference_moment_partition <- function(object, problem, configuration, xi) {
  if (!is(object, "ELresultMISSPEC")) {
    return(list(xi = numeric(0L), xi_index = integer(0L),
                known_valid_index = integer(0L)))
  }
  model <- configuration$model %||% object@diagnostics$model %||%
    object@diagnostics$profile$model
  if (is.null(model) && is(problem@misspecification, "ELMisspecification")) {
    model <- problem@misspecification@model
  }
  r <- configuration$moment$dimension[2L] %||% length(object@lambda)
  known <- configuration$known_valid_index %||% object@known_valid_index
  if (is.null(configuration) && !length(known)) known <- problem@correct_index
  if (identical(model, "unknown_moment_validity") ||
      isTRUE(object@diagnostics$two_stage) ||
      (!length(known) && r > 0L && length(object@xi) == r)) {
    stop(paste(
      "[infer] Structural confidence intervals are unavailable for unknown",
      "moment validity with one unrestricted xi per moment: projecting out",
      "all offsets does not leave an identifying direction for theta.",
      "The fitted estimates remain available."
    ), call. = FALSE)
  }
  xi <- xi %||% object@xi
  if (!is.numeric(xi) || any(!is.finite(xi))) {
    stop("[infer] The auxiliary offsets must be finite and numeric.", call. = FALSE)
  }
  indices <- configuration$xi_index %||% object@xi_index
  if (is.null(model) || identical(model, "misspecification_compatibility") ||
      (is.null(configuration) && !length(indices) && length(xi))) {
    # Compatibility results use the complement of the original known subset.
    indices <- setdiff(seq_len(r), known)
  }
  if (r < 1L || !length(known) ||
      length(xi) != length(indices) ||
      anyNA(c(known, indices)) || anyDuplicated(c(known, indices)) ||
      !setequal(c(known, indices), seq_len(r))) {
    stop("[infer] The fitted known-valid moments and auxiliary coordinates do not partition the moments.",
         call. = FALSE)
  }
  order_index <- order(indices)
  list(xi = as.numeric(xi)[order_index], xi_index = as.integer(indices[order_index]),
       known_valid_index = sort(as.integer(known)))
}

#' @rdname infer
#' @param index Distinct one-based coefficient positions or coefficient names,
#'   in the requested order. The default selects all coefficients. Select fewer
#'   targets than observations, for example \code{index = 1:3}.
#' @param zeta Required positive, finite tolerance for the projection constraint.
#'   Supply it explicitly, independently of the estimation penalties
#'   \code{tau} and \code{tuning}. The default \code{NULL} signals a missing value.
#' @param alpha Significance level strictly between 0 and 1. The default
#'   \code{0.05} gives a 95\% marginal confidence interval for each target.
#' @param misspecification Optional compatibility flag. If supplied, it must
#'   agree with the fitted model. By default the method uses the result class.
#' @param control Optional \code{\link{SolverControl}} for the projected refit.
#'   The default uses the controls stored in \code{problem}.
#' @param solveropt Named list of low-level solver overrides for the refit.
#' @param xi Optional auxiliary offsets for a misspecification fit with a
#'   known-valid subset. The default uses the fitted offsets.
#' @param ecos_control Controls for the projection solver, as returned by
#'   \code{\link[ECOSolveR]{ecos.control}()}.
#' @param verbose Logical. Print solver progress if \code{TRUE}.
#' @export
#' @importFrom ECOSolveR ecos.control
setMethod("infer",
          signature(object = "ELresult", problem = "ELproblem"),
          function(object,
                   problem,
                   index = seq_along(object@theta),
                   zeta = NULL,
                   alpha = 0.05,
                   misspecification = FALSE,
                   control = NULL,
                   solveropt = list(),
                   xi = NULL,
                   ecos_control = ecos.control(),
                   verbose = FALSE) {
             if (is(object, "ELresultHMAMIS") || identical(problem@method, "HMAMIS")) {
               stop("[infer] Profile confidence intervals are unavailable for HMAMIS.",
                    call. = FALSE)
             }
            if (length(object@theta) == 0)
              stop("[infer] ELresult contains empty theta vector.")

            if (!isTRUE(object@converged))
              stop("[infer] The fitted object is not converged; interval inference was not run.")

            if (is.null(problem@moment) || is.null(problem@moment@moment_fun))
              stop("[infer] The supplied ELproblem does not have a valid moment function.")

            if (!is.numeric(alpha) || length(alpha) != 1L ||
                !is.finite(alpha) || alpha <= 0 || alpha >= 1)
              stop("[infer] 'alpha' must be a scalar in (0, 1).")

            if (is.null(zeta))
              stop(paste0(
                "[infer] Supply the inference tuning 'zeta' explicitly; ",
                "it is distinct from the estimation tuning parameters."
              ))

            if (!is.numeric(zeta) || length(zeta) != 1L ||
                !is.finite(zeta) || zeta <= 0)
              stop("[infer] 'zeta' must be a positive finite scalar.")

            if (is.null(control)) control <- problem@control
            if (!is(control, "SolverControl"))
              stop("[infer] 'control' must be a SolverControl object.")

            misspecified <- is(object, "ELresultMISSPEC")
            if (!missing(misspecification) &&
                (!is.logical(misspecification) || length(misspecification) != 1L ||
                 is.na(misspecification) || misspecification != misspecified)) {
              stop("[infer] 'misspecification' must agree with the fitted result class.",
                   call. = FALSE)
            }
            if (!is.null(xi) && !misspecified) {
              stop("[infer] 'xi' is used only for misspecification fits.", call. = FALSE)
            }

            theta_hat <- object@theta
            param_names <- names(theta_hat)

            if (is.character(index)) {
              if (is.null(param_names))
                stop("[infer] Cannot match character indices because theta has no names.")
              idx_match <- match(index, param_names)
              if (anyNA(idx_match))
                stop("[infer] Unable to match all character indices to theta names.")
              index_int <- as.integer(idx_match)
            } else {
              if (!.is_integer_value(index))
                stop("[infer] 'index' must contain integer parameter positions.")
              index_int <- as.integer(index)
            }

            if (length(index_int) == 0L)
              stop("[infer] 'index' must contain at least one position.")

            if (anyDuplicated(index_int))
              stop("[infer] 'index' must not contain duplicates.")

            if (any(is.na(index_int)))
              stop("[infer] 'index' contains NA values.")

            if (any(index_int < 1L) || any(index_int > length(theta_hat)))
              stop("[infer] 'index' out of bounds.")

            base_ctrl <- problem@solveropt %||% list()
            .assert_named_list(solveropt, "solveropt")
            ctrl_opts <- .problem_domain_options(
              .as_legacy_solver_options(control, modifyList(base_ctrl, solveropt, keep.null = TRUE)),
              .problem_bound(problem)
            )

            binding <- .check_fit_configuration(object, problem, "infer")
            partition <- .inference_moment_partition(
              object, problem, binding$configuration, xi
            )

            ci_res <- inference_bridge(theta_hat,
                                       .problem_moment_fun(problem),
                                       index_int,
                                       partition$xi,
                                       partition$known_valid_index,
                                       zeta,
                                       alpha,
                                       ctrl_opts,
                                       ecos_control,
                                       verbose)

            if (is.null(ci_res$ci))
              stop("[infer] Inference backend returned no confidence intervals.")

            ci_mat <- as.matrix(ci_res$ci)

            if (!is.null(param_names)) {
              rownames(ci_mat) <- param_names[index_int]
            }
            colnames(ci_mat) <- c("lower", "upper")

            extra_zeta <- if (!is.null(ci_res$zeta_eff)) ci_res$zeta_eff else zeta

            backend_status <- as.character(ci_res$status %||% "backend_status_missing")
            backend_converged <- isTRUE(ci_res$converged)
            backend_diagnostics <- ci_res$diagnostics %||% list()
            target_names <- if (is.null(param_names)) paste0("theta", index_int) else
              param_names[index_int]
            profile_center <- if (backend_converged) {
              as.numeric(backend_diagnostics$profile_center)
            } else rep(NA_real_, length(index_int))
            inference_diagnostics <- utils::modifyList(
              list(
                contract_version = "1.3",
                method = "interval_inference",
                interval_construction = "transformed_information_normal",
                exact_profile_endpoint_assessed = FALSE,
                statistical_scope = "high_dimensional_transformed_normal",
                release_calibration = "oracle_supported_full_fit_pending",
                method_reference = "Chang, Shi and Zhang (2023), Section 5",
                zeta_source = "user_supplied",
                fit_binding = binding$status,
                estimate = stats::setNames(profile_center, target_names),
                initial_estimate = stats::setNames(
                  as.numeric(theta_hat[index_int]), target_names),
                xi_index = partition$xi_index,
                known_valid_index = partition$known_valid_index,
                status = backend_status,
                converged = backend_converged,
                control = .control_summary(control),
                backend = "transformed_normal_inference"
              ),
              backend_diagnostics
            )
            inference_diagnostics$status <- backend_status
            inference_diagnostics$converged <- backend_converged
            if (backend_converged) {
              inference_diagnostics$standard_error <- stats::setNames(
                as.numeric(backend_diagnostics$standard_error), target_names
              )
            }
            inference_diagnostics$quality <- if (backend_converged) {
              "numerically-completed"
            } else {
              "failed"
            }

            new("ELinference",
                ci    = ci_mat,
                index = as.integer(index_int),
                alpha = alpha,
                zeta  = extra_zeta,
                misspecification = length(partition$xi) > 0,
                status = backend_status,
                diagnostics = inference_diagnostics)
          })

#' @rdname result-diagnostics
#' @export
setMethod("fit_status", "ELinference", function(object) object@status)

#' @rdname result-diagnostics
#' @export
setMethod("diagnostics", "ELinference", function(object) object@diagnostics)

#' @rdname result-diagnostics
#' @export
setMethod("diagnose", "ELinference", function(object, ...) {
  converged <- .diagnostic_logical(object@diagnostics$converged)
  numerical_usable <- isTRUE(converged) && nrow(object@ci) > 0L &&
    all(is.finite(object@ci))
  .make_diagnostic_summary(
    type = "interval inference",
    method = object@diagnostics$method %||% "interval_inference",
    status = object@status,
    converged = converged,
    diagnostics = object@diagnostics,
    extra_work = c("reported intervals" = nrow(object@ci)),
    usable = numerical_usable
  )
})

.inference_parameter_index <- function(object, parm) {
  available <- rownames(object@ci)
  if (missing(parm) || is.null(parm)) return(seq_len(nrow(object@ci)))
  if (is.character(parm)) {
    if (is.null(available)) {
      stop("Character 'parm' requires interval row names.", call. = FALSE)
    }
    index <- match(parm, available)
    if (anyNA(index)) stop("Unknown interval parameter in 'parm'.", call. = FALSE)
    return(index)
  }
  index <- as.integer(parm)
  if (!length(index) || anyNA(index) || any(index < 1L) ||
      any(index > nrow(object@ci))) {
    stop("'parm' contains invalid interval positions.", call. = FALSE)
  }
  index
}

#' Extract intervals from an HDEL inference result
#'
#' The interval level is fixed when [infer()] is run. Requesting a different
#' level does not rescale an existing interval; rerun `infer()` instead.
#'
#' @param object An `ELinference` object.
#' @param parm Optional interval names or one-based positions.
#' @param level Confidence level already stored in `object`.
#' @param ... Unused.
#' @return A two-column matrix containing lower and upper limits.
#' @md
#' @importFrom stats confint
#' @export
setMethod("confint", "ELinference", function(object, parm,
                                               level = 1 - object@alpha,
                                               ...) {
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("'level' must be one number in (0, 1).", call. = FALSE)
  }
  stored_level <- 1 - object@alpha
  if (!isTRUE(all.equal(level, stored_level, tolerance = 1e-12))) {
    stop(
      "The requested level differs from the stored interval level; rerun infer().",
      call. = FALSE
    )
  }
  index <- .inference_parameter_index(object, parm)
  object@ci[index, , drop = FALSE]
})

#' Summarize HDEL interval inference
#'
#' @param object An `ELinference` object.
#' @param ... Unused.
#' @return A `summary.HDELinference` object with interval estimates, widths,
#'   numerical status, and the statistical construction label.
#' @md
#' @export
setMethod("summary", "ELinference", function(object, ...) {
  interval_names <- rownames(object@ci)
  if (is.null(interval_names)) {
    interval_names <- paste0("theta", object@index)
  }
  estimates <- as.numeric(object@diagnostics$estimate %||%
                            rowMeans(object@ci))
  if (length(estimates) != nrow(object@ci)) {
    estimates <- rep(NA_real_, nrow(object@ci))
  }
  intervals <- data.frame(
    parameter = interval_names,
    estimate = estimates,
    lower = object@ci[, 1L],
    upper = object@ci[, 2L],
    width = object@ci[, 2L] - object@ci[, 1L],
    stringsAsFactors = FALSE
  )
  structure(
    list(
      intervals = intervals,
      level = 1 - object@alpha,
      zeta = object@zeta,
      status = object@status,
      construction = object@diagnostics$interval_construction %||%
        "not_recorded",
      statistical_scope = object@diagnostics$statistical_scope %||%
        "not_recorded",
      exact_profile_endpoint_assessed = isTRUE(
        object@diagnostics$exact_profile_endpoint_assessed
      ),
      diagnostics = diagnose(object)
    ),
    class = "summary.HDELinference"
  )
})

#' @export
print.summary.HDELinference <- function(x, ...) {
  cat("HDEL Interval Inference\n",
      "------------------------\n", sep = "")
  cat("status       :", x$status, "\n")
  cat("level        :", format(x$level), "\n")
  cat("construction :", x$construction, "\n")
  print(x$intervals, row.names = FALSE)
  invisible(x)
}

#' Plot HDEL intervals
#'
#' @param x An `ELinference` object.
#' @param main Optional plot title.
#' @param xlab Horizontal-axis label.
#' @param ... Additional arguments passed to the plotting call.
#' @return Invisibly, the interval table used for the plot.
#' @md
#' @export
plot.ELinference <- function(x, main = NULL, xlab = "Parameter", ...) {
  table <- summary(x)$intervals
  if (!nrow(table) || any(!is.finite(as.matrix(table[, c(
    "estimate", "lower", "upper"
  )])))) {
    stop("Finite intervals and estimates are required for plotting.",
         call. = FALSE)
  }
  position <- seq_len(nrow(table))
  graphics::plot(
    table$estimate, position, xlim = range(c(table$lower, table$upper)),
    ylim = c(0.5, nrow(table) + 0.5), yaxt = "n", ylab = "",
    xlab = xlab,
    main = if (is.null(main)) "HDEL intervals" else main, ...
  )
  graphics::axis(2L, at = position, labels = table$parameter, las = 1L)
  graphics::segments(table$lower, position, table$upper, position)
  graphics::points(table$estimate, position, pch = 19L)
  invisible(table)
}
