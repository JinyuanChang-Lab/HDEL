#include "sampler.h"         // logstar, dlogstar
#include "optim.h"
#include "pg_optim.h"
#include "misspec_optim.h"
#include "inference.h"
#include "prox.h"
#include "profile.h"
#include "multiplier-solve.h"
#include <cmath>
// [[Rcpp::depends(RcppArmadillo)]]
using namespace Rcpp;

static bool private_solver_flag(const Rcpp::List& options, const char* name) {
  SEXP flag = options.attr(name);
  return TYPEOF(flag) == LGLSXP && Rf_xlength(flag) == 1 && LOGICAL(flag)[0] == TRUE;
}
#ifdef HDEL_INTERNAL_MULTIPLIER_BENCHMARK
static bool benchmark_multiplier_requested(const Rcpp::List& options) {
  return private_solver_flag(options, "hdel_test_checked_multiplier");
}
#endif

// Check Armadillo's reduction groups, not the OpenMP thread cap.
// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector hdel_reduction_runtime_cpp() {
#if defined(ARMA_USE_OPENMP)
  return Rcpp::IntegerVector::create(
    Rcpp::_["groups"] = arma::mp_thread_limit::get(),
    Rcpp::_["threshold"] = static_cast<int>(arma::arma_config::mp_threshold));
#else
  return Rcpp::IntegerVector::create(Rcpp::_["groups"] = 1,
                                     Rcpp::_["threshold"] = 0);
#endif
}

// [[Rcpp::export]]
Rcpp::List beta_solver(const arma::vec& beta0,
                       Rcpp::Function   g_fun,        // ← R function
                       double           nu,
                       double           tau,
                       Rcpp::List       opt_list,     // ← R list
                       Rcpp::RObject    prior_conf = R_NilValue,
                       std::string method = "MH",
                       bool verbose = false,
                       Rcpp::Nullable<Rcpp::IntegerVector> correct_index = R_NilValue,
                       std::string multiplier_penalty = "L1",
                       double multiplier_scad_shape = 3.7)
{
  SolverOpts opt;

  if (!opt_list.isNULL()){fill_from_list(opt, opt_list);}
  finalize_solver_opts(opt);
  if (method == "MH" || method == "MAMIS") {
    SEXP supplied_bounds = opt_list.attr("hdel_sampling_bounds");
    if (!Rf_isNull(supplied_bounds)) {
      opt.sampling_bounds = Rcpp::as<arma::mat>(supplied_bounds);
      const auto& bounds = opt.sampling_bounds;
      if (!bounds.n_rows || bounds.n_cols != 2 ||
          (bounds.n_rows != 1 && bounds.n_rows != beta0.n_elem) ||
          std::isfinite(opt.beta_bound) || opt.beta_norm != "inf") {
        Rcpp::stop("Invalid or conflicting sampling parameter interval.");
      }
      for (arma::uword i = 0; i < bounds.n_rows; ++i) {
        if (!(bounds(i, 0) < bounds(i, 1))) {
          Rcpp::stop("Each sampling interval must have lower < upper.");
        }
      }
    }
  }

  MomentFun g_cpp = [&](const arma::vec& b){
    return Rcpp::as<arma::mat>(g_fun(b));
  };
  LambdaSolver lambda_solver = hdel_multiplier::full_solver();

  MultiplierPenaltyKind multiplier_penalty_kind;
  if (multiplier_penalty == "L1") {
    multiplier_penalty_kind = MultiplierPenaltyKind::l1;
  } else if (multiplier_penalty == "SCAD") {
    multiplier_penalty_kind = MultiplierPenaltyKind::scad;
  } else {
    Rcpp::stop("multiplier_penalty must be 'L1' or 'SCAD'.");
  }
  if (multiplier_penalty_kind == MultiplierPenaltyKind::scad &&
      (!(multiplier_scad_shape > 2.0) ||
       !std::isfinite(multiplier_scad_shape))) {
    Rcpp::stop("multiplier_scad_shape must be finite and greater than two.");
  }
  if (method != "PG" &&
      multiplier_penalty_kind != MultiplierPenaltyKind::l1) {
    Rcpp::stop("The experimental SCAD multiplier backend is available only for method = 'PG'.");
  }

  if (method == "MAMIS") {
    // This internal opt-in leaves default IPM dispatch unchanged.
    return MAMIS_sampler(beta0, g_cpp, nu, opt, prior_conf, verbose,
      private_solver_flag(opt_list, "hdel_mamis_certified_multiplier"));
  }
  if (method == "MH") {
#ifdef HDEL_INTERNAL_MULTIPLIER_BENCHMARK
    const bool trial = benchmark_multiplier_requested(opt_list);
    hdel_multiplier::CandidateCounts counts;
    if (trial) {
      lambda_solver = wrap_solver<IPMWorkspace>(
        [&counts](const arma::mat& G, double v, const SolverOpts& o, IPMWorkspace& wk) {
          hdel_multiplier::solve(G, v, o, wk, hdel_multiplier::Input::validate, &counts);
        });
    }
#endif
    Rcpp::List result = MH_sampler(beta0, g_cpp, nu, opt, lambda_solver, prior_conf, verbose);
#ifdef HDEL_INTERNAL_MULTIPLIER_BENCHMARK
    if (trial) {
      Rcpp::List report = result["diagnostics"];
      report["candidate_attempted"] = static_cast<double>(counts.attempted);
      report["candidate_accepted"] = static_cast<double>(counts.accepted);
      result["diagnostics"] = report;
    }
#endif
    return result;
  } else if(method == "OPTIM")
    return Optimizer(beta0, g_cpp, nu, tau, opt, lambda_solver, verbose,
      private_solver_flag(opt_list, "hdel_optim_exact_start"));
  else if(method == "PG")
    return ProximalGradientOptimizer(
      beta0, g_cpp, nu, tau, opt, lambda_solver,
      multiplier_penalty_kind, multiplier_scad_shape, verbose,
      Rcpp::RObject(opt_list.attr("hdel_pg_linear_gradient"))
    );
  else if(method == "MISSPEC") {
    arma::uvec arma_idx;
    if (correct_index.isNotNull()) {
      Rcpp::IntegerVector corr = correct_index.get();
      std::vector<arma::uword> idx_vec;
      idx_vec.reserve(corr.size());
      for (int val : corr) {
        if (val <= 0) {
          Rcpp::stop("correct_index must contain positive integers.");
        }
        idx_vec.push_back(static_cast<arma::uword>(val));
      }
      arma_idx.set_size(idx_vec.size());
      for (std::size_t i = 0; i < idx_vec.size(); ++i) {
        arma_idx[i] = idx_vec[i];
      }
    }
    else{
      Rcpp::stop("correct_index can not be null");
    }
    return MisspecOptimizer(beta0, arma_idx, g_cpp, nu, tau, opt, lambda_solver, verbose);
  }
  else Rcpp::stop("Not implemented");
}

// Fit one stage; R validates the initial fit before constructing adaptive weights.
// [[Rcpp::export]]
Rcpp::List unknown_validity_stage_solver(
    const arma::vec& initial_parameter,
    Rcpp::Function g_fun,
    int theta_dimension,
    double pi,
    double nu,
    double tau,
    std::string stage,
    Rcpp::List opt_list,
    Rcpp::Nullable<Rcpp::NumericVector> initial_theta = R_NilValue,
    double adaptive_floor = 0.0,
    bool penalize_theta = false,
    double scad_shape = 3.7,
    bool verbose = false)
{
  if (theta_dimension <= 0 ||
      initial_parameter.n_elem <= static_cast<arma::uword>(theta_dimension) ||
      !initial_parameter.is_finite()) {
    Rcpp::stop("The unknown-validity stage requires a finite theta-and-xi initial parameter.");
  }
  if (pi < 0.0 || nu < 0.0 || tau < 0.0 ||
      !std::isfinite(pi) || !std::isfinite(nu) || !std::isfinite(tau)) {
    Rcpp::stop("pi, nu, and tau must be finite and non-negative.");
  }

  SolverOpts opt;
  if (!opt_list.isNULL()) fill_from_list(opt, opt_list);
  finalize_solver_opts(opt);

  MomentFun g_cpp = [&](const arma::vec& theta) {
    return Rcpp::as<arma::mat>(g_fun(theta));
  };
  const arma::vec theta_start = initial_parameter.head(theta_dimension);
  const arma::mat initial_moments = g_cpp(theta_start);
  if (initial_moments.n_rows == 0 || initial_moments.n_cols == 0 ||
      !initial_moments.is_finite()) {
    Rcpp::stop("The moment function must return a finite, non-empty matrix.");
  }
  const std::size_t moment_dimension = initial_moments.n_cols;
  if (initial_parameter.n_elem !=
      static_cast<arma::uword>(theta_dimension) + moment_dimension) {
    Rcpp::stop("The unknown-validity parameter must contain theta followed by one xi per moment.");
  }

  arma::vec fixed_initial_theta;
  if (initial_theta.isNotNull()) {
    fixed_initial_theta = Rcpp::as<arma::vec>(initial_theta.get());
  }
  const ProfileAdapter profile = make_unknown_validity_profile(
    stage, g_cpp, static_cast<std::size_t>(theta_dimension),
    moment_dimension, pi, tau, fixed_initial_theta,
    adaptive_floor, penalize_theta, scad_shape
  );
  LambdaSolver lambda_solver = hdel_multiplier::full_solver();
  return ProfiledProximalGradientOptimizer(
    initial_parameter, profile, nu, opt, lambda_solver, "MISSPEC", verbose
  );
}

// Known-valid subset: apply SCAD to uncertain multipliers via weighted L1 surrogates.
// [[Rcpp::export]]
Rcpp::List known_validity_stage_solver(
    const arma::vec& initial_parameter,
    Rcpp::Function g_fun,
    int theta_dimension,
    Rcpp::IntegerVector valid_moments,
    double pi,
    double nu,
    Rcpp::List opt_list,
    bool penalize_theta = true,
    double scad_shape = 3.7,
    double multiplier_scad_shape = 3.7,
    bool verbose = false)
{
  if (theta_dimension <= 0 ||
      initial_parameter.n_elem < static_cast<arma::uword>(theta_dimension) ||
      !initial_parameter.is_finite()) {
    Rcpp::stop("The known-validity stage requires a finite augmented starting parameter.");
  }
  if (pi < 0.0 || nu < 0.0 || !std::isfinite(pi) || !std::isfinite(nu)) {
    Rcpp::stop("pi and nu must be finite and non-negative.");
  }
  if (!(scad_shape > 2.0) || !std::isfinite(scad_shape) ||
      !(multiplier_scad_shape > 2.0) ||
      !std::isfinite(multiplier_scad_shape)) {
    Rcpp::stop("SCAD shape parameters must be finite and greater than two.");
  }

  SolverOpts opt;
  if (!opt_list.isNULL()) fill_from_list(opt, opt_list);
  finalize_solver_opts(opt);

  MomentFun g_cpp = [&](const arma::vec& theta) {
    return Rcpp::as<arma::mat>(g_fun(theta));
  };
  const arma::vec theta_start = initial_parameter.head(theta_dimension);
  const arma::mat initial_moments = g_cpp(theta_start);
  if (initial_moments.n_rows == 0 || initial_moments.n_cols == 0 ||
      !initial_moments.is_finite()) {
    Rcpp::stop("The moment function must return a finite, non-empty matrix.");
  }
  const std::size_t moment_dimension = initial_moments.n_cols;

  arma::uvec correct(valid_moments.size());
  for (int j = 0; j < valid_moments.size(); ++j) {
    const int value = valid_moments[j];
    if (value <= 0 || value > static_cast<int>(moment_dimension)) {
      Rcpp::stop("valid_moments must contain 1-based indices within the moment dimension.");
    }
    correct[j] = static_cast<arma::uword>(value - 1);
  }
  const arma::uvec sorted_correct = arma::sort(correct);
  correct = arma::unique(sorted_correct);
  if (correct.n_elem != sorted_correct.n_elem) {
    Rcpp::stop("valid_moments must not contain duplicates.");
  }
  if (!penalize_theta &&
      correct.n_elem < static_cast<arma::uword>(theta_dimension)) {
    Rcpp::stop(
      "The low-dimensional known-valid set must contain at least theta_dimension moments."
    );
  }
  arma::uvec uncertain_indicator(moment_dimension, arma::fill::ones);
  uncertain_indicator.elem(correct).zeros();
  const arma::uvec uncertain = arma::find(uncertain_indicator == 1);
  if (initial_parameter.n_elem !=
      static_cast<arma::uword>(theta_dimension) + uncertain.n_elem) {
    Rcpp::stop(
      "The known-validity parameter must contain theta followed by one xi per uncertain moment."
    );
  }

  const ProfileAdapter profile = make_known_validity_profile(
    g_cpp, static_cast<std::size_t>(theta_dimension), moment_dimension,
    correct, uncertain, pi, penalize_theta, scad_shape,
    MultiplierPenaltyKind::scad, multiplier_scad_shape
  );
  LambdaSolver lambda_solver = hdel_multiplier::full_solver();
  return ProfiledProximalGradientOptimizer(
    initial_parameter, profile, nu, opt, lambda_solver, "MISSPEC", verbose
  );
}

// [[Rcpp::export]]
double scad_prox_test_bridge(double z,
                             double tau,
                             double scale,
                             double a = 3.7)
{
  return scad_prox_scalar(z, tau, scale, a);
}

// [[Rcpp::export]]
double l1_prox_test_bridge(double z, double threshold)
{
  return l1_prox_scalar(z, threshold);
}

// Both misspecification routes share this coordinate-metric check.
// [[Rcpp::export]]
arma::vec vector_prox_test_bridge(
    const arma::vec& point,
    const arma::vec& steps,
    double tuning,
    const arma::vec& weights,
    std::string penalty = "SCAD",
    double n = 1.0,
    double shape = 3.7)
{
  OuterPenaltyKind kind;
  if (penalty == "SCAD") {
    kind = OuterPenaltyKind::scad;
  } else if (penalty == "L1") {
    kind = OuterPenaltyKind::l1;
  } else {
    Rcpp::stop("penalty must be 'L1' or 'SCAD'.");
  }
  PenaltyOperator operation(kind, tuning, shape, weights);
  return operation.proximal_map(point, steps, n);
}

// [[Rcpp::export]]
Rcpp::List weighted_ipm_test_bridge(
    const arma::mat& moments,
    double nu,
    const arma::vec& weights,
    Rcpp::List opt_list)
{
  if (moments.n_rows == 0 || moments.n_cols == 0 || !moments.is_finite()) {
    Rcpp::stop("moments must be a finite, non-empty matrix.");
  }
  if (!(nu > 0.0) || !std::isfinite(nu)) {
    Rcpp::stop("nu must be finite and strictly positive for the IPM validation bridge.");
  }
  if (weights.n_elem != moments.n_cols || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    Rcpp::stop("weights must be finite, non-negative, and match ncol(moments).");
  }

  SolverOpts opt;
  if (!opt_list.isNULL()) fill_from_list(opt, opt_list);
  finalize_solver_opts(opt);

  IPMWorkspace workspace(moments.n_rows, moments.n_cols);
  workspace.set_penalty_mask(weights);
#ifdef HDEL_INTERNAL_MULTIPLIER_BENCHMARK
  hdel_multiplier::CandidateCounts counts;
  const bool trial = benchmark_multiplier_requested(opt_list);
  if (trial) {
    hdel_multiplier::solve(moments, nu, opt, workspace,
                           hdel_multiplier::Input::validate, &counts);
  } else
#endif
  hdel_multiplier::solve(moments, nu, opt, workspace);

  const KKTDiagnostics kkt = profile_inner_kkt_diagnostics(
    moments, workspace.lam, nu, weights,
    opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
    opt.ipm_scale_floor
  );
  const arma::vec predictor = 1.0 + moments * workspace.lam;
  const double objective = arma::accu(logstar(predictor, workspace.thresh)) -
    static_cast<double>(moments.n_rows) * nu *
    arma::dot(weights, arma::abs(workspace.lam));

  Rcpp::List out;
  out["lambda"] = workspace.lam;
#ifdef HDEL_INTERNAL_MULTIPLIER_BENCHMARK
  if (trial) {
    out["candidate_attempted"] = static_cast<double>(counts.attempted);
    out["candidate_accepted"] = static_cast<double>(counts.accepted);
  }
#endif
  out["objective"] = objective;
  out["min_predictor"] = predictor.min();
  out["converged"] = workspace.converged;
  out["iterations"] = static_cast<int>(workspace.nt_iters);
  out["reported_primal_objective"] = workspace.primal_objective;
  out["reported_dual_objective"] = workspace.dual_objective;
  out["reported_duality_gap"] = workspace.duality_gap;
  out["reported_relative_gap"] = workspace.relative_gap;
  out["duality_gap_available"] = workspace.duality_gap_available;
  out["stop_reason"] = workspace.stop_reason;
  out["stopping_kkt_residual"] = workspace.stopping_kkt_residual;
  out["stopping_kkt_threshold"] = workspace.stopping_kkt_threshold;
  out["kkt_passed"] = kkt.passed;
  out["raw_kkt_passed"] = kkt.raw_passed;
  out["scale_invariant_kkt_passed"] = kkt.scale_invariant_passed;
  out["domain_valid"] = kkt.domain_valid;
  out["kkt_residual"] = kkt.residual;
  out["kkt_threshold"] = kkt.threshold;
  out["scale_invariant_kkt_residual"] = kkt.scale_invariant_residual;
  out["scale_invariant_kkt_threshold"] = kkt.scale_invariant_threshold;
  out["active_kkt_residual"] = kkt.active_residual;
  out["inactive_kkt_residual"] = kkt.inactive_residual;
  out["boundedness_checked"] = workspace.boundedness_checked;
  out["unbounded_direction_detected"] =
    workspace.unbounded_direction_detected;
  out["boundedness_margin"] = workspace.boundedness_margin;
  out["boundedness_iterations"] =
    static_cast<int>(workspace.boundedness_iterations);
  out["route_stage"] = workspace.route_stage;
  out["route_attempts"] = static_cast<int>(workspace.route_attempts);
  out["fallback_used"] = workspace.fallback_used;
  out["core_stop_reason"] = workspace.core_stop_reason;
  out["weights"] = weights;
  out["nu"] = nu;
  return out;
}

// Test the SCAD multiplier profile at fixed moments via weighted L1 surrogates.
// [[Rcpp::export]]
Rcpp::List scad_multiplier_test_bridge(
    const arma::mat& moments,
    double nu,
    double scad_shape,
    Rcpp::List opt_list)
{
  if (moments.n_rows == 0 || moments.n_cols == 0 || !moments.is_finite()) {
    Rcpp::stop("moments must be a finite, non-empty matrix.");
  }
  if (!(nu > 0.0) || !std::isfinite(nu)) {
    Rcpp::stop("nu must be finite and strictly positive.");
  }
  if (!(scad_shape > 2.0) || !std::isfinite(scad_shape)) {
    Rcpp::stop("scad_shape must be finite and greater than two.");
  }

  SolverOpts opt;
  if (!opt_list.isNULL()) fill_from_list(opt, opt_list);
  finalize_solver_opts(opt);

  MomentFun fixed_moments = [moments](const arma::vec&) {
    return moments;
  };
  const ProfileAdapter profile = make_correct_specification_profile(
    fixed_moments, 1, 0.0, 3.7,
    MultiplierPenaltyKind::scad, scad_shape
  );
  const arma::vec parameter(1, arma::fill::zeros);
  IPMWorkspace workspace(moments.n_rows, moments.n_cols);
  LambdaSolver lambda_solver = hdel_multiplier::full_solver();
  const ProfileState state = evaluate_profile(
    parameter, profile, nu, opt, lambda_solver, workspace
  );

  Rcpp::List out;
  out["lambda"] = state.lambda;
  out["objective"] = state.smooth_objective;
  out["converged"] = state.inner_solver_converged;
  out["status"] = state.inner_status;
  out["iterations"] = static_cast<int>(state.inner_iterations);
  out["majorization_iterations"] =
    static_cast<int>(state.inner_majorization_iterations);
  out["warm_start_uses"] =
    static_cast<int>(state.inner_warm_start_uses);
  out["work_limit_reached"] = state.inner_work_limit_reached;
  out["majorization_converged"] = state.inner_majorization_converged;
  out["majorization_monotone"] = state.inner_majorization_monotone;
  out["majorization_parameter_change"] =
    state.inner_majorization_parameter_change;
  out["majorization_objective_change"] =
    state.inner_majorization_objective_change;
  out["majorization_objective_path"] =
    state.inner_majorization_objective_path;
  out["zero_cleanup_attempted"] = state.inner_zero_cleanup_attempted;
  out["zero_cleanup_accepted"] = state.inner_zero_cleanup_accepted;
  out["zero_cleanup_count"] =
    static_cast<int>(state.inner_zero_cleanup_count);
  out["zero_cleanup_max_abs"] = state.inner_zero_cleanup_max_abs;
  out["zero_cleanup_objective_change"] =
    state.inner_zero_cleanup_objective_change;
  out["active_polish_attempted"] = state.inner_active_polish_attempted;
  out["active_polish_accepted"] = state.inner_active_polish_accepted;
  out["active_polish_converged"] = state.inner_active_polish_converged;
  out["active_polish_iterations"] =
    static_cast<int>(state.inner_active_polish_iterations);
  out["active_polish_initial_residual"] =
    state.inner_active_polish_initial_residual;
  out["active_polish_final_residual"] =
    state.inner_active_polish_final_residual;
  out["active_polish_objective_change"] =
    state.inner_active_polish_objective_change;
  out["active_polish_status"] = state.inner_active_polish_status;
  out["kkt_passed"] = state.inner_kkt.passed;
  out["kkt_residual"] = state.inner_kkt.residual;
  out["kkt_threshold"] = state.inner_kkt.threshold;
  out["scale_invariant_kkt_passed"] =
    state.inner_kkt.scale_invariant_passed;
  out["domain_valid"] = state.inner_kkt.domain_valid;
  out["min_predictor"] = arma::min(1.0 + moments * state.lambda);
  out["unbounded"] = state.inner_unbounded;
  out["boundedness_checked"] = state.inner_boundedness_checked;
  out["boundedness_margin"] = state.inner_boundedness_margin;
  out["route_stage"] = state.inner_route_stage;
  out["route_attempts"] = static_cast<int>(state.inner_route_attempts);
  out["core_status"] = state.inner_core_status;
  out["multiplier_penalty"] = state.multiplier_penalty;
  out["multiplier_solver"] = state.multiplier_solver;
  return out;
}

// [[Rcpp::export]]
Rcpp::List profile_contract_test_bridge(
    std::string profile,
    int theta_dimension,
    int moment_dimension,
    Rcpp::IntegerVector correct_index,
    double tuning,
    Rcpp::Nullable<Rcpp::NumericVector> xi_weights = R_NilValue,
    std::string multiplier_penalty = "L1",
    double multiplier_scad_shape = 3.7)
{
  if (theta_dimension <= 0 || moment_dimension <= 0 || tuning < 0.0) {
    Rcpp::stop("Invalid dimensions or tuning in profile contract bridge.");
  }
  MomentFun dummy_moment = [moment_dimension](const arma::vec& theta) {
    arma::mat out(2, static_cast<arma::uword>(moment_dimension),
                  arma::fill::zeros);
    const double shift = theta.n_elem ? theta(0) : 0.0;
    for (int j = 0; j < moment_dimension; ++j) {
      out.col(static_cast<arma::uword>(j)).fill(
        static_cast<double>(j + 1) + shift
      );
    }
    return out;
  };

  if (profile == "correct") {
    const MultiplierPenaltyKind kind = multiplier_penalty == "SCAD" ?
      MultiplierPenaltyKind::scad : MultiplierPenaltyKind::l1;
    if (multiplier_penalty != "L1" && multiplier_penalty != "SCAD") {
      Rcpp::stop("multiplier_penalty must be 'L1' or 'SCAD'.");
    }
    return make_correct_specification_profile(
      dummy_moment, static_cast<std::size_t>(theta_dimension), tuning,
      3.7, kind, multiplier_scad_shape
    ).descriptor(true);
  }
  if (profile != "known_validity" && profile != "unknown_validity") {
    Rcpp::stop(
      "profile must be 'correct', 'known_validity', or 'unknown_validity'."
    );
  }

  arma::uvec correct(correct_index.size());
  for (int j = 0; j < correct_index.size(); ++j) {
    const int value = correct_index[j];
    if (value <= 0 || value > moment_dimension) {
      Rcpp::stop("correct_index must contain valid 1-based moment indices.");
    }
    correct[j] = static_cast<arma::uword>(value - 1);
  }
  const arma::uvec sorted_correct = arma::sort(correct);
  correct = arma::unique(sorted_correct);
  if (correct.n_elem != sorted_correct.n_elem) {
    Rcpp::stop("correct_index must not contain duplicates.");
  }
  arma::uvec indicator(moment_dimension, arma::fill::ones);
  if (correct.n_elem > 0) indicator.elem(correct).zeros();
  const arma::uvec uncertain = arma::find(indicator == 1);

  if (xi_weights.isNotNull()) {
    Rcpp::stop("xi_weights is no longer accepted by the split profile contract.");
  }
  if (profile == "known_validity") {
    const ProfileAdapter known = make_known_validity_profile(
      dummy_moment, static_cast<std::size_t>(theta_dimension),
      static_cast<std::size_t>(moment_dimension), correct, uncertain,
      tuning, false
    );
    return known.descriptor(true);
  }

  if (correct.n_elem > 0) {
    Rcpp::stop("unknown_validity does not accept correct_index.");
  }
  const arma::vec theta_initial(theta_dimension, arma::fill::zeros);
  const ProfileAdapter initial = make_unknown_validity_profile(
    "initial", dummy_moment, static_cast<std::size_t>(theta_dimension),
    static_cast<std::size_t>(moment_dimension), tuning, 0.5
  );
  const ProfileAdapter adaptive = make_unknown_validity_profile(
    "adaptive", dummy_moment, static_cast<std::size_t>(theta_dimension),
    static_cast<std::size_t>(moment_dimension), tuning, 0.5,
    theta_initial
  );
  const arma::vec parameter(theta_dimension + moment_dimension, arma::fill::zeros);
  arma::vec shifted_parameter = parameter;
  shifted_parameter(0) = 1.0;
  arma::vec thresholded_parameter = parameter;
  thresholded_parameter(0) = -1.0;
  const arma::mat initial_moments = initial.moment_matrix(parameter);
  const arma::mat adaptive_moments = adaptive.moment_matrix(parameter);
  const arma::mat shifted_initial_moments =
    initial.moment_matrix(shifted_parameter);
  const arma::mat shifted_adaptive_moments =
    adaptive.moment_matrix(shifted_parameter);
  const arma::mat thresholded_initial_moments =
    initial.moment_matrix(thresholded_parameter);
  return Rcpp::List::create(
    Rcpp::_ ["contract_version"] = "1.0",
    Rcpp::_ ["test_threshold_tau"] = 0.5,
    Rcpp::_ ["initial"] = initial.descriptor(false),
    Rcpp::_ ["adaptive"] = adaptive.descriptor(false),
    Rcpp::_ ["initial_resolved_multiplier_weights"] =
      initial.resolve_multiplier_penalty_weights(parameter, initial_moments),
    Rcpp::_ ["adaptive_resolved_multiplier_weights"] =
      adaptive.resolve_multiplier_penalty_weights(parameter, adaptive_moments),
    Rcpp::_ ["initial_shifted_multiplier_weights"] =
      initial.resolve_multiplier_penalty_weights(
        shifted_parameter, shifted_initial_moments
      ),
    Rcpp::_ ["adaptive_shifted_multiplier_weights"] =
      adaptive.resolve_multiplier_penalty_weights(
        shifted_parameter, shifted_adaptive_moments
      ),
    Rcpp::_ ["initial_thresholded_multiplier_weights"] =
      initial.resolve_multiplier_penalty_weights(
        thresholded_parameter, thresholded_initial_moments
      )
  );
}


//' @export
// [[Rcpp::interfaces(r, cpp)]]
// [[Rcpp::export]]
Rcpp::List lam_solve(const arma::vec& beta0,
                       Rcpp::Function   g_fun,        // ← R function
                       double           nu,
                       Rcpp::List       opt_list,     // ← R list
                       bool verbose = false)
{
  SolverOpts opt;
  if (!opt_list.isNULL()){fill_from_list(opt, opt_list);}
  finalize_solver_opts(opt);
  MomentFun g_cpp = [&](const arma::vec& b){
    return Rcpp::as<arma::mat>(g_fun(b));
  };
  LambdaSolver lambda_solver = hdel_multiplier::full_solver();


  arma::mat Gee = g_cpp(beta0);
  const std::size_t r = Gee.n_cols;
  const double n = Gee.n_rows;

  IPMWorkspace wk(n, r);
  lambda_solver(Gee, nu, opt, wk);

  const arma::vec weights(r, arma::fill::ones);
  const KKTDiagnostics kkt = profile_inner_kkt_diagnostics(
    Gee, wk.lam, nu, weights,
    opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
    opt.ipm_scale_floor
  );
  const arma::vec predictor = 1.0 + Gee * wk.lam;

  Rcpp::List out;
  out["lambda"] = wk.lam;
  out["beta"] = beta0;
  out["converge"] = wk.converged; // legacy alias
  out["converged"] = wk.converged;
  out["niter"] = static_cast<int>(wk.nt_iters); // legacy alias
  out["iterations"] = static_cast<int>(wk.nt_iters);
  out["method"] = wk.method;
  out["status"] = wk.stop_reason;
  out["stop_reason"] = wk.stop_reason;
  out["core_stop_reason"] = wk.core_stop_reason;
  out["kkt_passed"] = kkt.passed;
  out["raw_kkt_passed"] = kkt.raw_passed;
  out["kkt_residual"] = kkt.residual;
  out["kkt_threshold"] = kkt.threshold;
  out["scale_invariant_kkt_passed"] = kkt.scale_invariant_passed;
  out["scale_invariant_kkt_residual"] = kkt.scale_invariant_residual;
  out["scale_invariant_kkt_threshold"] = kkt.scale_invariant_threshold;
  out["active_kkt_residual"] = kkt.active_residual;
  out["inactive_kkt_residual"] = kkt.inactive_residual;
  out["domain_valid"] = kkt.domain_valid;
  out["min_predictor"] = predictor.min();
  out["duality_gap_available"] = wk.duality_gap_available;
  out["reported_duality_gap"] = wk.duality_gap;
  out["reported_relative_gap"] = wk.relative_gap;
  out["route_stage"] = wk.route_stage;
  out["route_attempts"] = static_cast<int>(wk.route_attempts);
  out["fallback_used"] = wk.fallback_used;
  out["boundedness_checked"] = wk.boundedness_checked;
  out["unbounded_direction_detected"] = wk.unbounded_direction_detected;
  out["boundedness_margin"] = wk.boundedness_margin;
  return out;
}

// [[Rcpp::export]]
Rcpp::List inference_bridge(const arma::vec& theta_hat,
                            Rcpp::Function   g_fun,
                            Rcpp::IntegerVector index,
                            arma::vec        xi,
                            arma::uvec       correct_idx,
                            double           zeta,
                            double           quantile,
                            Rcpp::List       opt_list,
                            SEXP             ecos_control,
                            bool             verbose = false
                            )
{
  if (theta_hat.n_elem == 0)
    Rcpp::stop("theta_hat must be a non-empty vector.");


  SolverOpts opt;
  if (!opt_list.isNULL())
    fill_from_list(opt, opt_list);
  finalize_solver_opts(opt);


  MomentFun g_cpp = [&](const arma::vec& b) {
    return Rcpp::as<arma::mat>(g_fun(b));
  };

  arma::uvec idx;
  if (index.size() == 0) {
    idx = arma::regspace<arma::uvec>(0, theta_hat.n_elem - 1);
  } else {
    std::vector<unsigned int> idx_vec;
    idx_vec.reserve(index.size());
    for (int val : index) {
      if (val <= 0)
        Rcpp::stop("Indices must be positive (1-based).");
      idx_vec.push_back(static_cast<unsigned int>(val - 1));
    }
    idx = arma::conv_to<arma::uvec>::from(idx_vec);
  }

  LambdaSolver lambda_solver = hdel_multiplier::full_solver();

  return CIs_PPEL(theta_hat,
                  g_cpp,
                  idx,
                  xi,
                  correct_idx,
                  zeta,
                  quantile,
                  opt,
                  ecos_control,
                  lambda_solver,
                  verbose
                  );
}
