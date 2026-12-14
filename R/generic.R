
#' Fit one high-dimensional empirical-likelihood problem
#'
#' `psolve()` fits one problem at fixed statistical tuning values. Use
#' [tune()] when several user-specified tuning candidates must be compared.
#' Optimization and sampling routes share the same empirical-likelihood
#' profile and interior-point multiplier solver.
#' The penalized criterion follows Chang, Tang and Wu (2018). For a
#' known-valid subset of moments, the estimator follows Chang, Shi and
#' Zhang (2023). The MH and MAMIS samplers follow Chang, Tang and Zhu (2025).
#' The fitted configuration, including any tuning overrides, is available in
#' `diagnostics(fit)$fit_configuration`. Retain the original `Moment` object
#' and parameter order when supplying a problem for downstream inference.
#'
#' HMAMIS uses a regularized horseshoe prior, a positive fixed multiplier
#' tuning value, and the supplied initial parameter or default zero vector.
#' Built-in and custom moments follow the same fitting rules. The native
#' backend encloses the true-log objective and checks both importance-weight
#' calculations. It uses IEEE binary64 and extended arithmetic with at least
#' 64 mantissa bits. Unsupported native configurations select a compact
#' proposal before sampling, with guarded profile checks and double-precision
#' prior integration. A failed native check does not switch the proposal.
#' Neither route needs an external interpreter or prior table. Use
#' [diagnostics()] to see which checks were performed.
#'
#' The HMAMIS coefficient vector is the sparse Equation (4) estimate. Use
#' `coef(fit, type = "ordinary")` for the ordinary weighted mean. Use
#' [parameter_draws()] and [importance_weights()] for post-fit calculations;
#' `importance_weights(fit, type = "eq4")` selects the Equation (4) weights.
#'
#' @param object An [ELproblem-class] object.
#' @param theta0 Optional parameter starting value overriding the problem seed.
#'   It is used directly unless `start_strategy = "auto"` is specified.
#' @param method Optional backend override: `"PG"`, `"OPTIM"`, `"MH"`,
#'   `"MAMIS"`, `"HMAMIS"`, or `"MISSPEC"`.
#' @param tuning Fixed multiplier-penalty tuning value.
#' @param tau Fixed parameter-penalty tuning value for optimization routes.
#' @param prior Optional [Prior()] override for sampling routes.
#' @param correct_index Optional compatibility override identifying known-valid
#'   moments; prefer [Misspecification()] for new code.
#' @param misspecification Optional [ELMisspecification-class] configuration.
#' @param stage_transition Transition rule for the unknown-validity two-stage
#'   estimator. `NULL` uses `"adaptive"`: screen the first-stage fit for a
#'   valid inner solution and usable weights; assess convergence at the
#'   second stage. `"strict"` and `"approximate"` retain the more
#'   restrictive first-stage rules.
#' @param control Optional [SolverControl()] override.
#' @param penalty Optional parameter-penalty override.
#' @param multiplier_penalty Optional multiplier-penalty override.
#' @param start_strategy Optional `"auto"` or `"user"` start policy. If both
#'   this argument and `theta0` are omitted, use the problem's stored policy.
#' @param start_control Optional named start-preparation overrides.
#' @param .prepared_start Reserved for package-managed repeated fits.
#' @param solveropt Optional named compatibility overrides for low-level
#'   solver options.
#' @param verbose Whether to print backend progress.
#' @param seed Optional positive integer for an MH, MAMIS, or HMAMIS fit. The result
#'   records the RNG kind, seed, and RNG states; a supplied seed does not alter
#'   the caller's RNG state.
#' @param ... Reserved for extensions. The ELproblem method rejects extra arguments.
#' @return An S4 result whose subclass corresponds to the selected backend.
#' @aliases psolve,ELproblem-method
#' @references
#' Chang, J., Tang, C. Y., & Wu, T. T. (2018). A new scope of penalized
#' empirical likelihood with high-dimensional estimating equations.
#' \emph{The Annals of Statistics}, \strong{46}, 3185--3216.
#' \doi{10.1214/17-AOS1655}.
#'
#' Chang, J., Shi, Z., & Zhang, J. (2023). Culling the herd of moments with
#' penalized empirical likelihood. \emph{Journal of Business & Economic
#' Statistics}, \strong{41}, 791--805.
#' \doi{10.1080/07350015.2022.2071903}.
#'
#' Chang, J., Tang, C. Y., & Zhu, Y. (2025). Bayesian penalized empirical
#' likelihood and Markov chain Monte Carlo sampling.
#' \emph{Journal of the Royal Statistical Society Series B: Statistical
#' Methodology}, \strong{87}, 1127--1149.
#' \doi{10.1093/jrsssb/qkaf009}.
#' @md
#' @export
setGeneric("psolve", function(object, theta0 = NULL, method = NULL,
                              tuning = NULL, tau = NULL, prior = NULL, correct_index = NULL,
                              misspecification = NULL,
                              stage_transition = NULL,
                              control = NULL, penalty = NULL,
                              multiplier_penalty = NULL,
                              start_strategy = NULL, start_control = NULL,
                              .prepared_start = NULL,
                              solveropt = NULL,
                              verbose = FALSE,
                              seed = NULL, ...) { standardGeneric("psolve") })

#' Select statistical tuning values
#'
#' Fits a user-specified tuning grid and selects a candidate by a
#' high-dimensional empirical-likelihood information criterion. This is
#' deliberately separate from [psolve()], which performs one fit at fixed
#' tuning values. For a known-valid subset of moments, the BIC follows
#' equation (6.2) of Chang, Shi and Zhang (2023).
#'
#' @param object An empirical-likelihood problem.
#' @param grid An \code{ELTuningGrid} from \code{\link{TuningGrid}}. For PG
#'   and OPTIM, supply candidate vectors for \code{tau} and \code{tuning}.
#'   The default rule B requires an explicit \code{Misspecification} model.
#' @param ... Optional `penalty` or `multiplier_penalty` for one-stage fits.
#'   The two-stage unknown-validity method accepts no extra arguments.
#' @return An `ELTuningResult` object.
#' @inherit infer references
#' @export
setGeneric("tune", function(object, grid, ...) standardGeneric("tune"))

#' Extract the selected tuning fit
#'
#' @param object An `ELTuningResult` object.
#' @return The selected empirical-likelihood fit, or `NULL` when no candidate
#'   satisfies the requested eligibility rule.
#' @export
setGeneric("selected_fit", function(object) standardGeneric("selected_fit"))

setGeneric("solve_lam", function(object, ...) { standardGeneric("solve_lam") })

#' Extract sampling results
#'
#' Accessors for parameter draws, MH acceptance rates, and importance weights.
#' The importance-weight effective sample size accessor applies to MAMIS.
#'
#' @param object An HDEL sampling result.
#' @param retained For MH, whether to remove the recorded warm-up portion.
#' @param phase One of `"sampling"`, `"warmup"`, or `"overall"`.
#' @param normalize Whether to normalize importance weights to sum to one.
#'   For HMAMIS, `normalize = FALSE, log = FALSE` returns weights relative to
#'   the largest weight.
#' @param log Whether to return log importance weights. With
#'   `normalize = TRUE`, the returned values are normalized log weights whose
#'   exponentials sum to one. With `normalize = FALSE`, the unnormalized log
#'   weights produced by the deterministic-mixture calculation are returned.
#' @param ... Reserved for future method-specific options.
#' @return `parameter_draws()` returns a parameter-by-draw matrix for a
#'   single result and a named list of such matrices for an MH-chain or MAMIS
#'   collection;
#'   `acceptance_rate()` returns one numeric value for a single chain and a
#'   named numeric vector for an MH-chain collection;
#'   `effective_sample_size()` returns one numeric value for a single MAMIS fit
#'   and a named vector for a MAMIS-run collection;
#'   `importance_weights()` returns one vector per MAMIS or HMAMIS fit or a
#'   named list for a MAMIS-run collection.
#' @md
#' @rdname sampling-accessors
#' @export
setGeneric("parameter_draws", function(object, retained = TRUE, ...) {
  standardGeneric("parameter_draws")
})

#' @rdname sampling-accessors
#' @export
setGeneric("acceptance_rate", function(object,
                                        phase = c("sampling", "warmup", "overall"),
                                        ...) {
  standardGeneric("acceptance_rate")
})

#' @rdname sampling-accessors
#' @export
setGeneric("importance_weights", function(object, normalize = TRUE,
                                           log = FALSE, ...) {
  standardGeneric("importance_weights")
})

#' @rdname sampling-accessors
#' @export
setGeneric("effective_sample_size", function(object, ...) {
  standardGeneric("effective_sample_size")
})

#' Extract fitted MH chains
#'
#' @param object An `ELresultMHChains` object.
#' @param successful Whether to omit failed chains.
#' @return A named list containing `ELresultMH` objects and, unless
#'   `successful = TRUE`, `NULL` entries for failed chains.
#' @export
setGeneric("chain_results", function(object, successful = FALSE) {
  standardGeneric("chain_results")
})

#' Extract fitted MAMIS runs
#'
#' @param object An `ELresultMAMISRuns` object.
#' @param successful Whether to omit runs that raised an R-level error.
#' @return A named list containing `ELresultMAMIS` objects and, unless
#'   `successful = TRUE`, `NULL` entries for failed runs.
#' @export
setGeneric("run_results", function(object, successful = FALSE) {
  standardGeneric("run_results")
})

#' Sampling-quality diagnostics
#'
#' Computes Monte Carlo diagnostics and displays them alongside, but separately
#' from, the numerical stability checks returned by [diagnose()]. For MH
#' results, one or more retained chains can be assessed using autocorrelation,
#' effective sample size, Monte Carlo standard error, and rank-normalized split
#' R-hat. For MAMIS results, the function summarizes final-weight concentration
#' and stagewise proposal adaptation. A repeated-MAMIS result additionally
#' reports runwise weight stability and descriptive cross-run estimate
#' dispersion. A result is marked `ready` only when both the
#' numerical-computation and Monte Carlo layers pass their configured gates.
#'
#' @param object An `ELresultMH`, `ELresultMHChains`, `ELresultMAMIS`, or
#'   `ELresultMAMISRuns` object.
#' @param chains Optional additional `ELresultMH` objects, supplied as one
#'   object or a list. They must target the same parameter vector. This must be
#'   `NULL` when `object` is an `ELresultMHChains` collection.
#' @param max_lag Maximum autocorrelation lag for MH ESS calculations. `NULL`
#'   chooses a length-dependent value.
#' @param rhat_threshold Broad warning threshold for rank-normalized split
#'   R-hat. It affects classification only.
#' @param minimum_ess_fraction Broad efficiency threshold for the ESS divided
#'   by the available draw count. For MH this produces a separate efficiency
#'   advisory and does not determine Monte Carlo reliability. For MAMIS it
#'   remains a weight-degeneracy warning threshold.
#' @param minimum_ess Minimum absolute ESS required for each MH parameter.
#'   Together with R-hat, this determines the multi-chain MH quality label.
#'   It does not affect MAMIS diagnostics.
#' @param ... Method-specific options.
#' @return An object of class `HDELSamplingDiagnostics` containing a compact
#'   parameter table, method-specific stage or weight summaries, thresholds,
#'   separate computation and Monte Carlo quality labels, an overall quality
#'   label, and a `ready` flag. The legacy `quality` field retains the Monte
#'   Carlo label for compatibility.
#' @md
#' @export
setGeneric(
  "sampling_diagnostics",
  function(object, chains = NULL, max_lag = NULL,
           rhat_threshold = 1.05, minimum_ess_fraction = 0.05,
           minimum_ess = 100, ...) {
    standardGeneric("sampling_diagnostics")
  }
)

#' Unified summaries for sampling results
#'
#' Produces a common parameter table for single and repeated MH or MAMIS
#' results. Reported lower and upper limits are empirical simulation quantiles,
#' not confidence intervals from the high-dimensional EL inference procedure.
#' Method-specific numerical and Monte Carlo quality remain attached to the
#' returned object.
#'
#' @param object An `ELresultMH`, `ELresultMHChains`, `ELresultMAMIS`, or
#'   `ELresultMAMISRuns` object.
#' @param probabilities Two probabilities strictly between zero and one.
#' @param ... Diagnostic thresholds forwarded to [sampling_diagnostics()].
#' @return An `HDELSamplingSummary` object containing a common parameter table,
#'   quality labels, and machine-readable user guidance.
#' @md
#' @export
setGeneric(
  "sampling_summary",
  function(object, probabilities = c(0.025, 0.975), ...) {
    standardGeneric("sampling_summary")
  }
)

#' Extract sampling proposal history
#'
#' @param object An `ELresultMH`, `ELresultMHChains`, `ELresultMAMIS`, or
#'   `ELresultMAMISRuns` object, or an `ELresultHMAMIS` object.
#' @param ... Reserved for future options.
#' @return For MH, a data frame containing the iteration, warm-up or sampling
#'   phase, proposal scale, and acceptance indicator. For an MH-chain
#'   collection, a named list of these data frames. For MAMIS, a list
#'   containing proposal means, proposal covariance matrices, the configured
#'   initial covariance scale, and a stagewise diagnostic data frame. For a
#'   MAMIS-run collection, a named list contains one such history per run.
#'   For HMAMIS, a list contains the proposal specification for each batch.
#' @md
#' @export
setGeneric("proposal_history", function(object, ...) {
  standardGeneric("proposal_history")
})

#' Interval inference for HDEL fits
#'
#' Computes marginal normal confidence intervals for selected structural
#' coefficients using projected empirical likelihood.
#'
#' @param object A converged HDEL fit. HMAMIS fits do not support this method.
#' @param problem The \code{ELproblem} used for estimation.
#' @param ... Arguments to the S4 method, including \code{index},
#'   \code{zeta} and \code{alpha}.
#' @return An \code{ELinference} object containing confidence intervals and
#'   diagnostics.
#' @aliases ELinference-class show,ELinference-method
#' @details
#' For a recent fit, the problem must reuse the fitted \code{Moment} object
#' and parameter order. HDEL checks the moment matrix at the fitting seed
#' and fingerprints fixed designs or checks additional points for a callback.
#' \code{"probes_verified"} means the recorded points agree; it does not
#' certify that a callback is unchanged everywhere. Older fits checked only
#' at the anchor report \code{"legacy_anchor_only"}. Those without a record
#' report \code{"legacy_unverified"}. Refit after changing the model or data.
#'
#' The inference backend reports direction-solver, profile,
#' inner-solver, rank, and final-route status. A failed numerical step returns
#' unavailable interval endpoints with an explicit non-converged status; such a
#' result is not silently treated as a completed interval calculation.
#' Check that \code{fit_status()} returns \code{"completed"} before interpreting
#' the endpoints. Use \code{diagnostics()} to inspect an incomplete calculation.
#' The transformed profile center is computed using the shared profiled
#' proximal-gradient backend, with no outer penalty and an unpenalized
#' transformed multiplier. This follows the projected re-estimation step in
#' Section 5 of Chang, Shi and Zhang (2023), with intervals based on
#' Theorem 5.1. The projected target Jacobian and
#' raw second moment are evaluated at the refitted center, holding the
#' transformation and nuisance coordinates fixed. \code{summary()} reports the
#' refitted center; \code{diagnostics()} retains the initial estimate and the
#' standard errors. Rank-deficient covariance or information does not produce
#' a regularized interval.
#'
#' Request a small subset of targets, with fewer targets than observations.
#' For a fit with a known-valid subset, the recorded auxiliary coordinate map
#' determines which moments are adjusted. A two-stage unknown-validity fit
#' with a free offset for every moment is not supported for structural
#' confidence intervals: projecting out all offsets leaves no exact
#' identifying direction for the structural target.
#' The result class determines whether the fit accounts for misspecification.
#' If the legacy \code{misspecification} flag is supplied explicitly, it must
#' agree with the fitted result class. An explicit auxiliary vector \code{xi}
#' is accepted only for misspecification fits.
#'
#' The refit starts at the fitted estimate; no automatic shrinking
#' neighborhood radius is imposed. The numerical checks do not establish the
#' statistical assumptions or finite-sample coverage. Completion requires inner KKT/domain checks, outer
#' stationarity, and relative parameter and objective changes. Small parameter
#' updates alone are not a convergence certificate. The requested estimation
#' and inference tuning values are not changed by this numerical procedure.
#' An explicit model parameter box is retained in the refit. If the fitted
#' estimate or the refit is on the boundary, this interior normal interval is
#' unavailable rather than truncated at the boundary.
#' Certified primal infeasibility of a requested direction constraint is reported
#' as \code{"direction_problem_infeasible"} and is kept distinct from a general
#' \code{"direction_solver_failure"}. The backend messages are retained in
#' \code{direction_failure_messages}. The package does not silently change
#' \code{zeta}, because doing so changes the requested inference problem.
#'
#' The normal interval construction is labelled \code{"transformed_information_normal"}.
#' @examples
#' X <- cbind(1 + seq(-1, 1, length.out = 21), rep(c(-1, 0, 1), 7))
#' model <- Moment(model = "mean", x = list(X = X))
#' problem <- ELproblem(model, parameter_names = c("mu", "delta"),
#'                      method = "PG", tau = 0.05, tuning = 0.1)
#' fit <- psolve(problem)
#' ci <- infer(fit, problem, index = "mu", zeta = 0.1, alpha = 0.05)
#' if (fit_status(ci) == "completed") confint(ci)
#'
#' @references
#' Chang, J., Shi, Z., & Zhang, J. (2023). Culling the herd of moments with
#' penalized empirical likelihood. \emph{Journal of Business & Economic
#' Statistics}, \strong{41}, 791--805.
#' \doi{10.1080/07350015.2022.2071903}.
#' @export
setGeneric("infer", function(object, problem, ...) { standardGeneric("infer") })

#' High-dimensional empirical-likelihood over-identification test
#'
#' Computes the maximum marginal empirical likelihood ratio in equation (8)
#' of Chang et al. (2021), with the Gaussian reference distribution from
#' equations (9)--(11). The default test set is the selected multiplier
#' support `Rn`.
#'
#' @param object A converged optimization-based HDEL result.
#' @param problem The `ELproblem` supplying the estimating functions.
#' @param J Optional 1-based moment indices. The default is `Rn`.
#' @param alpha Significance level.
#' @param control A list returned by `overid_control()`.
#' @param seed Optional integer seed. The caller's RNG state is restored.
#' @return An `ELoverid` object.
#' @references
#' Chang, J., Chen, S. X., Tang, C. Y., & Wu, T. T. (2021).
#' High-dimensional empirical likelihood inference.
#' \emph{Biometrika}, \strong{108}, 127--147.
#' \doi{10.1093/biomet/asaa051}.
#' @md
#' @export
setGeneric(
  "overid_test",
  function(object, problem = NULL, J = NULL, alpha = 0.05,
           control = overid_control(), seed = NULL) {
    standardGeneric("overid_test")
  }
)



#' Prior attached to an empirical-likelihood problem
#'
#' Retrieve or replace the `Prior()` specification stored in an `ELproblem`.
#' The `problem_` prefix avoids a case-only name collision with the `Prior()`
#' constructor on Windows.
#'
#' @param object An `ELproblem` object.
#' @param value A `Prior` object or `NULL`.
#' @return `problem_prior()` returns a `Prior` object or `NULL`. The replacement
#'   form returns the updated `ELproblem`.
#' @md
#' @rdname problem-prior
#' @export
setGeneric("problem_prior", function(object) standardGeneric("problem_prior"))

#' @rdname problem-prior
#' @export
setGeneric("problem_prior<-",
           function(object, value) standardGeneric("problem_prior<-"))

setGeneric("prior_dim", function(object) standardGeneric("prior_dim"))

#' Solver control accessors
#'
#' Inspect or replace the shared numerical control of an empirical likelihood
#' problem.
#'
#' @param object An `ELproblem` object.
#' @param value A `SolverControl` object.
#' @rdname problem-configuration
#' @md
#' @export
setGeneric("solver_control", function(object) standardGeneric("solver_control"))

#' @rdname problem-configuration
#' @export
setGeneric("solver_control<-", function(object, value) standardGeneric("solver_control<-"))

#' @rdname Penalty
#' @export
setGeneric("problem_penalty", function(object) standardGeneric("problem_penalty"))

#' @rdname Penalty
#' @export
setGeneric("problem_penalty<-", function(object, value) standardGeneric("problem_penalty<-"))

#' @export
setGeneric("problem_multiplier_penalty",
           function(object) standardGeneric("problem_multiplier_penalty"))

#' @export
setGeneric("problem_multiplier_penalty<-",
           function(object, value) standardGeneric("problem_multiplier_penalty<-"))

#' @rdname result-diagnostics
#' @export
setGeneric("fit_status", function(object) standardGeneric("fit_status"))

#' @rdname result-diagnostics
#' @export
setGeneric("diagnostics", function(object) standardGeneric("diagnostics"))

#' @rdname result-diagnostics
#' @export
setGeneric("diagnose", function(object, ...) standardGeneric("diagnose"))

#' @rdname selected-support
#' @export
setGeneric("selected_parameters",
           function(object, tolerance = NULL) {
             standardGeneric("selected_parameters")
           })

#' @rdname selected-support
#' @export
setGeneric("selected_moments",
           function(object, tolerance = NULL) {
             standardGeneric("selected_moments")
           })
