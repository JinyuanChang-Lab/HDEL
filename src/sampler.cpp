#include "sampler.h"         // logstar, dlogstar
#include "multiplier-solve.h"
#include <exception>
#include <limits>
#include <string>
#include <utility>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;

namespace {

double importance_ess(const arma::vec& weights)
{
  if (weights.n_elem == 0 || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    return NA_REAL;
  }
  const double total = arma::accu(weights);
  const double squares = arma::dot(weights, weights);
  if (!(total > 0.0) || !(squares > 0.0) ||
      !std::isfinite(total) || !std::isfinite(squares)) {
    return NA_REAL;
  }
  return total * total / squares;
}

double normalized_weight_entropy(const arma::vec& weights)
{
  if (weights.n_elem == 0 || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    return NA_REAL;
  }
  const double total = arma::accu(weights);
  if (!(total > 0.0) || !std::isfinite(total)) return NA_REAL;
  double entropy = 0.0;
  for (arma::uword i = 0; i < weights.n_elem; ++i) {
    if (weights(i) > 0.0) {
      const double normalized = weights(i) / total;
      entropy -= normalized * std::log(normalized);
    }
  }
  return std::isfinite(entropy) ? entropy : NA_REAL;
}

double maximum_normalized_weight(const arma::vec& weights)
{
  if (weights.n_elem == 0 || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    return NA_REAL;
  }
  const double total = arma::accu(weights);
  if (!(total > 0.0) || !std::isfinite(total)) return NA_REAL;
  return arma::max(weights) / total;
}

bool stabilized_exponential_weights(const arma::vec& log_weights,
                                    arma::vec& weights,
                                    double& shift)
{
  shift = -arma::datum::inf;
  for (arma::uword i = 0; i < log_weights.n_elem; ++i) {
    if (std::isnan(log_weights(i)) || log_weights(i) == arma::datum::inf) {
      return false;
    }
    if (std::isfinite(log_weights(i))) {
      shift = std::max(shift, log_weights(i));
    }
  }
  weights.zeros(log_weights.n_elem);
  if (!std::isfinite(shift)) return false;
  for (arma::uword i = 0; i < log_weights.n_elem; ++i) {
    if (std::isfinite(log_weights(i))) {
      weights(i) = std::exp(log_weights(i) - shift);
    }
  }
  const double total = arma::accu(weights);
  return weights.is_finite() && arma::all(weights >= 0.0) &&
    total > 0.0 && std::isfinite(total);
}

double log_sum_exp_row(const arma::mat& values, arma::uword row)
{
  double maximum = -arma::datum::inf;
  for (arma::uword col = 0; col < values.n_cols; ++col) {
    if (std::isnan(values(row, col))) return NA_REAL;
    if (values(row, col) == arma::datum::inf) return arma::datum::inf;
    if (std::isfinite(values(row, col))) {
      maximum = std::max(maximum, values(row, col));
    }
  }
  if (!std::isfinite(maximum)) return -arma::datum::inf;
  double total = 0.0;
  for (arma::uword col = 0; col < values.n_cols; ++col) {
    if (std::isfinite(values(row, col))) {
      total += std::exp(values(row, col) - maximum);
    }
  }
  return total > 0.0 ? maximum + std::log(total) : -arma::datum::inf;
}

arma::mat student_scale_from_covariance(const arma::mat& covariance,
                                        double df)
{
  // Preserve the established df = 3 floating-point route exactly.
  if (df == 3.0) return covariance / df;
  return covariance * ((df - 2.0) / df);
}

struct SamplingTargetEvaluation {
  bool in_parameter_domain{false};
  bool moments_valid{false};
  bool inner_attempted{false};
  bool inner_converged{false};
  bool prior_supported{false};
  bool target_finite{false};
  double empirical_likelihood_objective{
    std::numeric_limits<double>::quiet_NaN()
  };
  double log_prior{-arma::datum::inf};
  double log_target{-arma::datum::inf};
  std::string status{"not_evaluated"};
};

arma::mat prepare_sampling_moments(
    const arma::vec& parameter,
    arma::uword expected_rows,
    arma::uword expected_columns,
    const MomentFun& g_fun,
    const SolverOpts& opt,
    SamplingTargetEvaluation& out)
{
  out.in_parameter_domain = in_domain(parameter, opt);
  if (!out.in_parameter_domain) {
    out.status = "outside_parameter_domain";
    return arma::mat();
  }

  arma::mat moments = g_fun(parameter);
  if (moments.n_rows != expected_rows ||
      moments.n_cols != expected_columns) {
    Rcpp::stop(
      "The moment function changed its matrix dimensions during sampling."
    );
  }
  out.moments_valid = moments.is_finite();
  if (!out.moments_valid) {
    out.status = "nonfinite_moments";
    return arma::mat();
  }
  out.inner_attempted = true;
  return moments;
}

void complete_sampling_target(
    const arma::vec& parameter, const arma::mat& moments, double nu,
    bool inner_converged, const arma::vec& multiplier, double threshold,
    const LogPriorFun& log_prior, bool evaluate_prior,
    SamplingTargetEvaluation& out)
{
  out.inner_converged = inner_converged;
  if (!out.inner_converged) {
    out.status = "inner_solver_failure";
    return;
  }

  out.empirical_likelihood_objective = U_beta(
    multiplier, moments, nu, threshold
  );
  if (!std::isfinite(out.empirical_likelihood_objective)) {
    out.status = "nonfinite_empirical_likelihood";
    return;
  }

  if (evaluate_prior) {
    out.log_prior = log_prior(parameter);
    out.prior_supported = std::isfinite(out.log_prior);
    if (!out.prior_supported) {
      out.status = "zero_prior_support";
      return;
    }
  } else {
    out.log_prior = 0.0;
    out.prior_supported = true;
  }

  out.log_target = -out.empirical_likelihood_objective + out.log_prior;
  out.target_finite = std::isfinite(out.log_target);
  out.status = out.target_finite ? "valid" : "nonfinite_log_target";
}

SamplingTargetEvaluation evaluate_sampling_target(
    const arma::vec& parameter,
    arma::uword expected_rows,
    arma::uword expected_columns,
    MomentFun g_fun,
    double nu,
    const SolverOpts& opt,
    LambdaSolver lambda_solver,
    const LogPriorFun& log_prior,
    IPMWorkspace& workspace,
    bool evaluate_prior = true)
{
  SamplingTargetEvaluation out;
  const arma::mat moments = prepare_sampling_moments(
    parameter, expected_rows, expected_columns, g_fun, opt, out
  );
  if (!out.inner_attempted) return out;
  lambda_solver(moments, nu, opt, workspace);
  complete_sampling_target(parameter, moments, nu, workspace.converged,
                           workspace.lam, workspace.thresh,
                           log_prior, evaluate_prior, out);
  return out;
}

struct MamisBatchDraw {
  arma::mat moments;
  SamplingTargetEvaluation target;
  arma::vec multiplier;
  double inner_threshold{0.0};
  bool inner_converged{false};
  bool native_eligible{false};
  std::exception_ptr inner_exception;
};

struct MamisGuardDraw {
  SamplingTargetEvaluation target;
  arma::mat saved_moments;  // Only retained when a fast witness was accepted.
};

// Compare finite log weights on common support; this does not certify failed points.
double mamis_guard_log_radius(const SamplingTargetEvaluation& target,
                               const IPMWorkspace& wk, double n, double target_gap) {
  if (!std::isfinite(target.empirical_likelihood_objective))
    return std::numeric_limits<double>::infinity();
  if (!target.target_finite) return 0.0;
  if (!(target_gap > 0.0 && target_gap < 1.0) || !std::isfinite(wk.duality_gap))
    return std::numeric_limits<double>::infinity();
  const double magnitude = std::max(n, std::abs(target.empirical_likelihood_objective));
  return magnitude * target_gap / (1.0 - target_gap) +
    n * wk.duality_gap + 32.0 * std::numeric_limits<double>::epsilon() * magnitude;
}

bool mamis_guard_replay(const arma::vec& trial_log_weights, double threshold,
                        double radius) {
  arma::vec weight;
  double shift;
  if (!stabilized_exponential_weights(trial_log_weights, weight, shift)) return true;
  const double ess = importance_ess(weight);
  if (!std::isfinite(ess) || ess <= 0 || !std::isfinite(radius)) return true;
  if (threshold <= 0) return false;
  // Perturbing each finite log weight by at most radius changes
  // (sum w)^2 / sum(w^2) by at most a factor exp(4 * radius).
  return std::abs(std::log(ess / trial_log_weights.n_elem) - std::log(threshold)) <=
    4.0 * radius;
}
// Limit worker inputs to avoid overflow or underflow after rescaling.
constexpr double mamis_worker_magnitude_limit = 1e50;

int mamis_batch_worker_limit(
    const SolverOpts& opt, double nu, const Rcpp::RObject& prior,
    arma::uword n, arma::uword r, bool verbose, const char*& skip_reason)
{
  if (opt.mamis_batch_workers <= 1) return 1;
#if defined(_OPENMP)
  if (verbose || omp_in_parallel()) {
    skip_reason = "caller_execution_required";
    return 1;
  }
  const double limit = mamis_worker_magnitude_limit;
  if (!(nu >= 1.0 / limit && nu <= limit) ||
      !(opt.ipm_scale_floor >= 1.0 / limit && opt.ipm_scale_floor <= limit) ||
      !(opt.MU >= 1.0 / limit && opt.MU <= limit)) {
    skip_reason = "extreme_multiplier_scaling";
    return 1;
  }
#if defined(ARMA_USE_OPENMP)
  // Keep sizes that change Armadillo's accumulation order on the caller.
  const arma::uword threshold = arma::arma_config::mp_threshold;
  if (n >= threshold || r >= (threshold + 1u) / 2u) {
    skip_reason = "armadillo_reduction_order";
    return 1;
  }
#endif
  // Custom priors may observe caller state between proposal draws.
  if (!prior.isNULL() &&
      !(prior.isS4() && Rcpp::as<std::string>(prior.attr("class")) == "Prior" &&
        Rcpp::as<std::string>(prior.slot("family")) == "gaussian")) {
    skip_reason = "custom_prior";
    return 1;
  }
  const int available = std::min(omp_get_thread_limit(), omp_get_num_procs());
  const int planned = std::min(static_cast<int>(opt.mamis_batch_workers), available);
  if (planned < 2) {
    skip_reason = "native_thread_limit";
    return 1;
  }
  return planned;
#else
  (void) nu; (void) prior; (void) n; (void) r; (void) verbose;
  skip_reason = "openmp_unavailable";
  return 1;
#endif
}

int mamis_solve_batch(std::vector<MamisBatchDraw>& batch,
                      std::vector<IPMWorkspace>& workspaces,
                      IPMWorkspace& last_workspace, double nu,
                      const SolverOpts& opt, const LambdaSolver& lambda_solver)
{
  int last = -1;
  int valid = 0;
  const int count = static_cast<int>(batch.size());
  for (int i = 0; i < count; ++i) {
    if (batch[i].target.inner_attempted) {
      last = i;
      batch[i].native_eligible =
        arma::abs(batch[i].moments).max() <= mamis_worker_magnitude_limit;
      if (batch[i].native_eligible) ++valid;
    }
  }
  const int requested = std::min(static_cast<int>(workspaces.size()), valid);
  int used = 1;
  auto collect = [&](int i, const IPMWorkspace& wk) {
    auto& draw = batch[i];
    draw.inner_converged = wk.converged;
    if (wk.converged) {
      draw.multiplier = wk.lam;
      draw.inner_threshold = wk.thresh;
    }
    if (i == last) last_workspace = wk;
  };
#if defined(_OPENMP)
  if (requested > 1) {
#pragma omp parallel num_threads(requested)
    {
      IPMWorkspace& private_workspace = workspaces[omp_get_thread_num()];
#pragma omp single
      used = omp_get_num_threads();
#pragma omp for schedule(dynamic, 1)
      for (int i = 0; i < count; ++i) {
        if (!batch[i].native_eligible) continue;
        try {
          // Keep the worker's unit mask and cold start; reject zero penalties.
          hdel_multiplier::solve(batch[i].moments, nu, opt, private_workspace,
                                 hdel_multiplier::Input::worker_checked_positive_l1);
          collect(i, private_workspace);
        } catch (...) {
          batch[i].inner_exception = std::current_exception();
        }
      }
    }
  }
#else
  (void) requested;
#endif
  // Retry ineligible or failed draws on the caller in draw order.
  for (int i = 0; i < count; ++i) {
    if (batch[i].target.inner_attempted &&
        (requested < 2 || !batch[i].native_eligible || batch[i].inner_exception)) {
      IPMWorkspace& main_workspace = workspaces.front();
      lambda_solver(batch[i].moments, nu, opt, main_workspace);
      collect(i, main_workspace);
    }
  }
  return used;
}

void append_final_inner_diagnostics(Rcpp::List& diagnostics,
                                    const IPMWorkspace& workspace)
{
  diagnostics["final_inner_solver_converged"] = workspace.converged;
  diagnostics["final_inner_status"] = workspace.stop_reason;
  diagnostics["final_inner_core_status"] = workspace.core_stop_reason;
  diagnostics["final_inner_kkt_passed"] = workspace.converged;
  diagnostics["final_inner_raw_kkt_passed"] =
    std::isfinite(workspace.stopping_kkt_residual) &&
    workspace.stopping_kkt_residual <= workspace.stopping_kkt_threshold;
  diagnostics["final_inner_raw_kkt_residual"] =
    workspace.stopping_kkt_residual;
  diagnostics["final_inner_raw_kkt_threshold"] =
    workspace.stopping_kkt_threshold;
  diagnostics["final_inner_kkt_residual"] =
    workspace.scale_invariant_kkt_residual;
  diagnostics["final_inner_kkt_threshold"] =
    workspace.scale_invariant_kkt_threshold;
  diagnostics["final_inner_scale_invariant_kkt_passed"] =
    workspace.scale_invariant_kkt_passed;
  diagnostics["final_inner_scale_invariant_kkt_residual"] =
    workspace.scale_invariant_kkt_residual;
  diagnostics["final_inner_scale_invariant_kkt_threshold"] =
    workspace.scale_invariant_kkt_threshold;
  diagnostics["final_inner_domain_valid"] = workspace.domain_valid;
  diagnostics["final_inner_duality_gap_available"] =
    workspace.duality_gap_available;
  diagnostics["final_inner_duality_gap"] = workspace.duality_gap;
  diagnostics["final_inner_relative_gap"] = workspace.relative_gap;
  diagnostics["final_inner_route_stage"] = workspace.route_stage;
  diagnostics["final_inner_route_attempts"] =
    static_cast<int>(workspace.route_attempts);
  diagnostics["final_inner_fallback_used"] = workspace.fallback_used;
  diagnostics["final_inner_boundedness_checked"] =
    workspace.boundedness_checked;
  diagnostics["final_inner_unbounded"] =
    workspace.unbounded_direction_detected;
  diagnostics["final_inner_boundedness_margin"] =
    workspace.boundedness_margin;
}

struct CovarianceRecovery {
  arma::mat covariance;
  bool valid{false};
  bool eigenvalue_repair{false};
  bool additional_ridge{false};
  bool fallback_previous{true};
  double ridge_added{0.0};
  std::string action{"fallback_previous"};
};

bool covariance_factorizes(const arma::mat& covariance)
{
  if (covariance.n_rows == 0 ||
      covariance.n_rows != covariance.n_cols ||
      !covariance.is_finite()) {
    return false;
  }
  arma::mat factor;
  return arma::chol(factor, covariance, "lower") && factor.is_finite();
}

CovarianceRecovery recover_mamis_covariance(
    const arma::mat& candidate,
    const arma::mat& previous,
    double baseline_ridge,
    double condition_limit)
{
  CovarianceRecovery out;
  out.covariance = previous;
  if (candidate.n_rows == 0 || candidate.n_rows != candidate.n_cols ||
      !candidate.is_finite()) {
    out.valid = covariance_factorizes(previous);
    return out;
  }

  arma::mat stabilized = 0.5 * (candidate + candidate.t());
  arma::vec eigenvalues;
  arma::mat eigenvectors;
  const bool decomposition_ok = arma::eig_sym(
    eigenvalues, eigenvectors, stabilized
  );
  if (!decomposition_ok || !eigenvalues.is_finite() ||
      !eigenvectors.is_finite() || eigenvalues.n_elem == 0) {
    out.valid = covariance_factorizes(previous);
    return out;
  }

  const double maximum_eigenvalue = eigenvalues.max();
  if (!(maximum_eigenvalue > 0.0) || !std::isfinite(maximum_eigenvalue)) {
    out.valid = covariance_factorizes(previous);
    return out;
  }
  const double eigenvalue_floor = std::max(
    baseline_ridge, maximum_eigenvalue / condition_limit
  );
  arma::vec repaired_eigenvalues = eigenvalues;
  for (arma::uword index = 0; index < repaired_eigenvalues.n_elem; ++index) {
    if (repaired_eigenvalues(index) < eigenvalue_floor) {
      repaired_eigenvalues(index) = eigenvalue_floor;
      out.eigenvalue_repair = true;
    }
  }
  if (out.eigenvalue_repair) {
    stabilized = eigenvectors * arma::diagmat(repaired_eigenvalues) *
      eigenvectors.t();
    stabilized = 0.5 * (stabilized + stabilized.t());
  }

  if (!covariance_factorizes(stabilized)) {
    for (std::size_t attempt = 0; attempt < 3; ++attempt) {
      const double added = baseline_ridge * std::pow(10.0, attempt + 1.0);
      arma::mat ridge_candidate = stabilized +
        added * arma::eye(stabilized.n_rows, stabilized.n_cols);
      if (covariance_factorizes(ridge_candidate)) {
        stabilized = ridge_candidate;
        out.additional_ridge = true;
        out.ridge_added = added;
        break;
      }
    }
  }

  if (!covariance_factorizes(stabilized)) {
    out.valid = covariance_factorizes(previous);
    return out;
  }

  out.covariance = stabilized;
  out.valid = true;
  out.fallback_previous = false;
  if (out.eigenvalue_repair && out.additional_ridge) {
    out.action = "eigenvalue_floor+additional_ridge";
  } else if (out.eigenvalue_repair) {
    out.action = "eigenvalue_floor";
  } else if (out.additional_ridge) {
    out.action = "additional_ridge";
  } else {
    out.action = "none";
  }
  return out;
}

}

// Internal check for MAMIS covariance recovery.
// [[Rcpp::export]]
Rcpp::List mamis_covariance_recovery_test_bridge(
    const arma::mat& candidate,
    const arma::mat& previous,
    double baseline_ridge,
    double condition_limit)
{
  const CovarianceRecovery recovery = recover_mamis_covariance(
    candidate, previous, baseline_ridge, condition_limit
  );
  return Rcpp::List::create(
    Rcpp::Named("covariance") = recovery.covariance,
    Rcpp::Named("valid") = recovery.valid,
    Rcpp::Named("eigenvalue_repair") = recovery.eigenvalue_repair,
    Rcpp::Named("additional_ridge") = recovery.additional_ridge,
    Rcpp::Named("fallback_previous") = recovery.fallback_previous,
    Rcpp::Named("ridge_added") = recovery.ridge_added,
    Rcpp::Named("action") = recovery.action
  );
}

Rcpp::List MH_sampler(const arma::vec& beta0,
                        MomentFun   g_fun,
                        double           nu,
                        const SolverOpts& opt,
                        LambdaSolver     lambda_solver,
                        Rcpp::RObject    prior_conf,
                        bool verbose = false)
{
  LogPriorFun log_prior = make_log_prior(prior_conf);
  if (!in_domain(beta0, opt)) {
    Rcpp::stop("The initial MH parameter lies outside the configured domain.");
  }
  arma::mat Gee = g_fun(beta0);
  const std::size_t p = beta0.n_elem, r = Gee.n_cols;
  if (Gee.n_rows == 0 || r < 2 || !Gee.is_finite()) {
    Rcpp::stop(
      "The MH sampler requires a finite, non-empty moment matrix with at least two columns."
    );
  }
  std::size_t accept = 0;
  std::size_t warmup_accept = 0, sampling_accept = 0;
  std::size_t domain_rejections = 0, prior_zero_rejections = 0;
  std::size_t invalid_moment_evaluations = 0;
  std::size_t nonfinite_target_evaluations = 0;
  const double n = Gee.n_rows;
  const double automatic_sigma_prop =
    (3.5 + (n-120)/80.0) / std::sqrt(n*std::log(r));
  double sigma_prop = opt.mh_proposal_scale > 0.0 ?
    opt.mh_proposal_scale : automatic_sigma_prop;
  if (!(sigma_prop > 0.0) || !std::isfinite(sigma_prop)) {
    Rcpp::stop("The automatic MH proposal scale is not finite and positive.");
  }
  const double initial_sigma_prop = sigma_prop;
  double log_sigma = std::log(sigma_prop);
  double gamma;
  arma::mat beta_iter(p, (opt.iter_sl + 1), arma::fill::zeros);
  arma::vec proposal_scale_history(opt.iter_sl, arma::fill::zeros);
  arma::uvec accepted_history(opt.iter_sl, arma::fill::zeros);
  arma::vec curr_beta(p), pro_beta(p);
  IPMWorkspace wk(n, r);
  double log_ratio, alpha;
  std::size_t inner_failures = 0;
  std::size_t inner_calls = 0;

  beta_iter.col(0) = beta0;
  curr_beta = beta0;
  SamplingTargetEvaluation current = evaluate_sampling_target(
    curr_beta, static_cast<arma::uword>(n), r, g_fun, nu, opt,
    lambda_solver, log_prior, wk
  );
  inner_calls += current.inner_attempted;
  if (!current.inner_converged) {
    Rcpp::stop("The initial MH multiplier solve failed: " + wk.stop_reason);
  }
  if (!current.prior_supported || !current.target_finite) {
    Rcpp::stop("The initial MH parameter has zero or invalid prior density.");
  }
  for (std::size_t iter = 0; iter < opt.iter_sl; ++iter) {
    proposal_scale_history(iter) = sigma_prop;
    pro_beta = curr_beta + sigma_prop * arma::randn<arma::vec>(p);
    SamplingTargetEvaluation proposed = evaluate_sampling_target(
      pro_beta, static_cast<arma::uword>(n), r, g_fun, nu, opt,
      lambda_solver, log_prior, wk
    );
    inner_calls += proposed.inner_attempted;
    if (!proposed.in_parameter_domain) {
      ++domain_rejections;
      alpha = 0.0;
    } else if (!proposed.moments_valid) {
      ++invalid_moment_evaluations;
      alpha = 0.0;
    } else if (!proposed.inner_converged) {
      ++inner_failures;
      alpha = 0.0;
    } else if (!proposed.prior_supported) {
      ++prior_zero_rejections;
      alpha = 0.0;
    } else if (!proposed.target_finite) {
      ++nonfinite_target_evaluations;
      alpha = 0.0;
    } else {
      log_ratio = proposed.log_target - current.log_target;
      alpha = log_ratio >= 0.0 ? 1.0 : std::exp(log_ratio);
    }

    if(arma::randu<double>() <= alpha){
      accepted_history(iter) = 1;
      accept++;
      if (iter < opt.burn_in) ++warmup_accept;
      else ++sampling_accept;
      curr_beta = pro_beta;
      current = proposed;
    }
    beta_iter.col(1 + iter) = curr_beta;
    if (iter < opt.burn_in) {
      gamma = 1.0 / std::pow(iter + 1.0, opt.kappa);
      log_sigma += gamma * (alpha - opt.target_acc);
      sigma_prop = std::exp(log_sigma);
    }
  }
  const std::size_t sampling_iterations = opt.iter_sl - opt.burn_in;
  const std::size_t retained_draw_count =
    sampling_iterations / opt.mh_thinning;
  arma::uvec retained_columns(retained_draw_count);
  for (std::size_t draw = 0; draw < retained_draw_count; ++draw) {
    retained_columns(draw) = static_cast<arma::uword>(
      opt.burn_in + (draw + 1) * opt.mh_thinning
    );
  }
  const arma::uword retained_start = retained_columns(0);
  arma::vec beta_hat;
  if (opt.mh_thinning == 1) {
    beta_hat = arma::mean(
      beta_iter.cols(retained_start, beta_iter.n_cols - 1), 1
    );
  } else {
    beta_hat = arma::mean(beta_iter.cols(retained_columns), 1);
  }
  const SamplingTargetEvaluation endpoint = evaluate_sampling_target(
    beta_hat, static_cast<arma::uword>(n), r, g_fun, nu, opt,
    lambda_solver, log_prior, wk, false
  );
  inner_calls += endpoint.inner_attempted;

  const double acceptance_ratio =
    double(accept) / std::max(double(opt.iter_sl), 1.0);
  const double warmup_acceptance_ratio = opt.burn_in > 0 ?
    double(warmup_accept) / double(opt.burn_in) : NA_REAL;
  const double sampling_acceptance_ratio = sampling_iterations > 0 ?
    double(sampling_accept) / double(sampling_iterations) : NA_REAL;
  const std::string status = !endpoint.inner_converged ?
    "final_inner_failure" :
    (endpoint.target_finite ? "completed" : "final_target_failure");
  Rcpp::List diagnostics;
  diagnostics["sampling_contract_version"] = "1.3";
  diagnostics["sampler_completed"] = true;
  append_final_inner_diagnostics(diagnostics, wk);
  diagnostics["final_inner_solver_converged"] = endpoint.inner_converged;
  diagnostics["final_inner_kkt_passed"] = endpoint.inner_converged;
  diagnostics["final_inner_domain_valid"] =
    endpoint.inner_converged && wk.domain_valid;
  diagnostics["final_target_status"] = endpoint.status;
  diagnostics["final_target_valid"] = endpoint.target_finite;
  diagnostics["inner_calls"] = static_cast<int>(inner_calls);
  diagnostics["inner_solver_failures"] = static_cast<int>(inner_failures);
  diagnostics["domain_rejections"] = static_cast<int>(domain_rejections);
  diagnostics["invalid_moment_evaluations"] =
    static_cast<int>(invalid_moment_evaluations);
  diagnostics["nonfinite_target_evaluations"] =
    static_cast<int>(nonfinite_target_evaluations);
  diagnostics["prior_zero_rejections"] =
    static_cast<int>(prior_zero_rejections);
  diagnostics["accepted"] = static_cast<int>(accept);
  diagnostics["warmup_accepted"] = static_cast<int>(warmup_accept);
  diagnostics["sampling_accepted"] = static_cast<int>(sampling_accept);
  diagnostics["acceptance_ratio"] = acceptance_ratio;
  diagnostics["warmup_acceptance_ratio"] = warmup_acceptance_ratio;
  diagnostics["sampling_acceptance_ratio"] = sampling_acceptance_ratio;
  diagnostics["warmup_iterations"] = static_cast<int>(opt.burn_in);
  diagnostics["sampling_iterations"] =
    static_cast<int>(sampling_iterations);
  diagnostics["chain_columns"] = static_cast<int>(beta_iter.n_cols);
  diagnostics["retained_start_column"] =
    static_cast<int>(retained_start + 1);
  diagnostics["retained_columns"] = retained_columns + 1;
  diagnostics["retained_draws"] = static_cast<int>(retained_draw_count);
  diagnostics["mh_thinning"] = static_cast<int>(opt.mh_thinning);
  diagnostics["initial_proposal_scale"] = initial_sigma_prop;
  diagnostics["final_proposal_scale"] = sigma_prop;
  diagnostics["proposal_scale_history"] = proposal_scale_history;
  diagnostics["accepted_history"] = accepted_history;
  diagnostics["proposal_scale_source"] = opt.mh_proposal_scale > 0.0 ?
    "user" : "automatic";
  diagnostics["parameter_norm"] = opt.beta_norm;
  diagnostics["parameter_bound"] = opt.beta_bound;
  if (opt.sampling_bounds.n_rows) diagnostics["bounds"] = opt.sampling_bounds;
  diagnostics["inner_route_stage"] = wk.route_stage;
  diagnostics["inner_route_attempts"] =
    static_cast<int>(wk.route_attempts);
  diagnostics["inner_fallback_used"] = wk.fallback_used;
  diagnostics["inner_unbounded"] = wk.unbounded_direction_detected;

  arma::vec final_lambda = wk.lam;
  if (!endpoint.inner_attempted) {
    final_lambda.set_size(r);
    final_lambda.fill(arma::datum::nan);
  }

  return List::create(_["beta_est"] = beta_hat,
                        _["beta_draws"] = beta_iter,
                        _["lambda"] = final_lambda,
                        _["niter"] = static_cast<int>(opt.iter_sl),
                        _["accept_rio"] = acceptance_ratio,
                        _["accept_ratio"] = acceptance_ratio,
                        _["converged"] = endpoint.inner_converged &&
                          endpoint.target_finite,
                        _["status"] = status,
                        _["inner_solver_failures"] =
                          static_cast<int>(inner_failures),
                        _["inner_route_stage"] = wk.route_stage,
                        _["diagnostics"] = diagnostics,
                        _["method"] = "MH");
}


Rcpp::List MAMIS_sampler(const arma::vec& beta0,
                         MomentFun   g_fun,
                         double           nu,
                         const SolverOpts& opt,
                         Rcpp::RObject    prior_conf,
                         bool verbose,
                         bool certified_multiplier)
{
  arma::wall_clock clk;
  const LambdaSolver lambda_solver = hdel_multiplier::full_solver();
  std::vector<double> stage_sec(opt.K_iter);
  std::vector<int> stage_mamis_batch_workers(opt.K_iter, 1);
  LogPriorFun log_prior = make_log_prior(prior_conf);
  double deno_Nk;
  if (!in_domain(beta0, opt)) {
    Rcpp::stop("The initial MAMIS parameter lies outside the configured domain.");
  }
  arma::mat Gee = g_fun(beta0);
  const std::size_t p = beta0.n_elem, r = Gee.n_cols;
  if (Gee.n_rows == 0 || r < 2 || !Gee.is_finite()) {
    Rcpp::stop(
      "The MAMIS sampler requires a finite, non-empty moment matrix with at least two columns."
    );
  }
  const double n = Gee.n_rows;

  const std::size_t K_iter = opt.K_iter;

  arma::uvec Nk(K_iter);
  for (std::size_t k=0; k<K_iter; ++k)
    Nk(k) = opt.nk0 + opt.nk_step * k;

  const double df  = opt.df;
  // Convert Student-t covariance to scale: Sig * (df - 2) / df.
  const double covariance_to_scale = (df - 2.0) / df;
  const arma::mat eps = opt.eps_cov*arma::eye(p,p);
  double log_det_S , sign, C, log_phi;
  arma::mat invS;
  const double S_K = arma::accu(Nk),
    const_C =lgamma((p+df)/2.0) - lgamma(df/2.0) - 0.5 * p * (std::log(df) + std::log(M_PI)),
    half_nu_plus_p = 0.5 * (p + df);;

  arma::mat beta_draws(p, S_K, arma::fill::zeros);
  arma::vec log_weight(S_K, arma::fill::value(-arma::datum::inf));
  arma::vec log_pos (S_K, arma::fill::value(-arma::datum::inf));
  arma::vec beta(p), mean(p, arma::fill::zeros);

  arma::mat MU(p, K_iter + 1, arma::fill::zeros);
  arma::mat LOG_DENO(S_K, K_iter, arma::fill::zeros);
  arma::cube SIG(p, p, K_iter+1, arma::fill::zeros);



  arma::vec mu  = beta0;
  arma::mat Sig =
    opt.mamis_initial_covariance_scale * arma::eye(p,p);

  MU.col(0)  = mu;
  SIG.slice(0) = Sig;

  IPMWorkspace wk(n, r);
  // Cap buffered moments and multipliers at 32 MiB, excluding worker scratch.
  const long double draw_bytes =
    (static_cast<long double>(n) + 1.0L) * r * sizeof(double);
  const std::size_t batch_capacity = static_cast<std::size_t>(std::min(
    64.0L, (32.0L * 1024.0L * 1024.0L) / draw_bytes
  ));
  const char* batch_skip_reason = nullptr;
  const int requested_workers = mamis_batch_worker_limit(
    opt, nu, prior_conf, Gee.n_rows, r, verbose, batch_skip_reason
  );
  std::vector<IPMWorkspace> batch_workspaces;
  if (requested_workers > 1 && batch_capacity > 1) {
    batch_workspaces.reserve(requested_workers);
    for (int i = 0; i < requested_workers; ++i) {
      batch_workspaces.emplace_back(static_cast<arma::uword>(n), r);
    }
  } else if (requested_workers > 1) {
    batch_skip_reason = "mamis_batch_workspace_budget";
  }
  std::size_t offset = 0;
  std::size_t inner_failures = 0;
  std::size_t inner_calls = 0;
  std::size_t domain_rejections = 0;
  std::size_t prior_zero_draws = 0;
  std::size_t invalid_moment_evaluations = 0;
  std::size_t nonfinite_target_evaluations = 0;
  arma::uvec stage_inner_failures(K_iter, arma::fill::zeros);
  arma::uvec stage_domain_rejections(K_iter, arma::fill::zeros);
  arma::uvec stage_positive_weights(K_iter, arma::fill::zeros);
  arma::uvec stage_weights_valid(K_iter, arma::fill::zeros);
  arma::uvec stage_update_applied(K_iter, arma::fill::zeros);
  arma::uvec stage_weight_degenerate(K_iter, arma::fill::zeros);
  arma::uvec stage_consecutive_degenerate(K_iter, arma::fill::zeros);
  arma::uvec stage_covariance_update_valid(K_iter, arma::fill::zeros);
  arma::uvec stage_covariance_eigenvalue_repaired(
    K_iter, arma::fill::zeros
  );
  arma::uvec stage_covariance_additional_ridge(K_iter, arma::fill::zeros);
  arma::uvec stage_covariance_fallback_previous(K_iter, arma::fill::zeros);
  arma::vec stage_weight_ess(K_iter, arma::fill::zeros);
  arma::vec stage_maximum_normalized_weight(
    K_iter, arma::fill::value(NA_REAL)
  );
  arma::vec stage_weight_entropy(K_iter, arma::fill::value(NA_REAL));
  arma::vec stage_entropy_ess(K_iter, arma::fill::value(NA_REAL));
  arma::vec stage_covariance_min_eigenvalue(K_iter, arma::fill::zeros);
  arma::vec stage_covariance_condition(K_iter, arma::fill::zeros);
  arma::vec stage_covariance_ridge_added(K_iter, arma::fill::zeros);
  arma::vec stage_log_weight_shift(
    K_iter, arma::fill::value(-arma::datum::inf)
  );
  std::vector<std::string> stage_covariance_recovery(
    K_iter, "not_requested"
  );
  std::size_t consecutive_degenerate_stages = 0;
  std::size_t maximum_consecutive_degenerate_stages = 0;
  std::size_t degeneracy_trigger_stage = 0;
  bool persistent_weight_degeneracy = false;
  // Custom priors may use RNG or have side effects; preserve call order.
  const bool guard_prior_supported = certified_multiplier && (prior_conf.isNULL() ||
    (prior_conf.isS4() && Rcpp::as<std::string>(prior_conf.attr("class")) == "Prior" &&
     Rcpp::as<std::string>(prior_conf.slot("family")) == "gaussian"));
  const bool checked_serial = guard_prior_supported && opt.mamis_batch_workers == 1;
  const std::size_t guard_stages = certified_multiplier ? K_iter : 0;
  hdel_multiplier::CandidateCounts candidate_counts;
  arma::uvec guard_replay_points(guard_stages, arma::fill::zeros);
  arma::uvec guard_restored_points(guard_stages, arma::fill::zeros);
  arma::uvec guard_stock_round(guard_stages, arma::fill::zeros);
  arma::vec guard_radius(guard_stages, arma::fill::zeros);

  for (std::size_t k = 0; k<K_iter; ++k){
    clk.tic();
    const arma::mat proposal_scale = student_scale_from_covariance(Sig, df);
    const arma::vec covariance_eigenvalues = arma::eig_sym(Sig);
    const double minimum_eigenvalue = covariance_eigenvalues.min();
    const double maximum_eigenvalue = covariance_eigenvalues.max();
    stage_covariance_min_eigenvalue(k) = minimum_eigenvalue;
    stage_covariance_condition(k) = minimum_eigenvalue > 0.0 ?
      maximum_eigenvalue / minimum_eigenvalue : arma::datum::inf;
    arma::log_det(log_det_S, sign, proposal_scale);
    if (sign <= 0) Rcpp::stop("Σ not PD");
    invS = safe_inverse(proposal_scale);
    C = const_C - 0.5 * log_det_S;

    auto record_target = [&](std::size_t index, const arma::vec& draw,
                             const SamplingTargetEvaluation& evaluated) {
      inner_calls += evaluated.inner_attempted;
      if (!evaluated.in_parameter_domain) {
        ++domain_rejections;
        ++stage_domain_rejections(k);
      } else if (!evaluated.moments_valid) {
        ++invalid_moment_evaluations;
      } else if (!evaluated.inner_converged) {
        ++inner_failures;
        ++stage_inner_failures(k);
      } else if (!evaluated.prior_supported) {
        ++prior_zero_draws;
      } else if (!evaluated.target_finite) {
        ++nonfinite_target_evaluations;
      } else {
        log_phi = log_phi_one(draw, mu, invS, C, half_nu_plus_p, df);
        log_pos(index) = evaluated.log_target;
        log_weight(index) = log_pos(index) - log_phi;
      }
    };

    const bool checked_round = checked_serial &&
      (draw_bytes + sizeof(MamisGuardDraw)) * Nk(k) <= 32.0L * 1024.0L * 1024.0L;
    if (certified_multiplier && !checked_round) guard_stock_round(k) = 1;
    if (checked_round) {
      const std::size_t count = Nk(k);
      std::vector<MamisGuardDraw> prepared(count);
      arma::vec guarded_log_weights(count, arma::fill::value(-arma::datum::inf));
      double radius = 0;
      std::size_t fast_count = 0;
      for (std::size_t i = 0; i < count; ++i) {
        if (i % 64 == 0) Rcpp::checkUserInterrupt();
        beta = arma::mvnrnd(mean, proposal_scale) *
          std::sqrt(df / arma::chi2rnd(df)) + mu;
        beta_draws.col(offset + i) = beta;
        auto& row = prepared[i];
        arma::mat G = prepare_sampling_moments(beta, Gee.n_rows, r, g_fun, opt, row.target);
        if (!row.target.inner_attempted) continue;
        hdel_multiplier::solve(G, nu, opt, wk, hdel_multiplier::Input::validate,
                               &candidate_counts);
        complete_sampling_target(beta, G, nu, wk.converged, wk.lam, wk.thresh,
                                 log_prior, true, row.target);
        if (row.target.target_finite) {
          guarded_log_weights(i) = row.target.log_target -
            log_phi_one(beta, mu, invS, C, half_nu_plus_p, df);
        }
        if (wk.route_stage == "working_set") {
          radius = std::max(radius, mamis_guard_log_radius(row.target, wk, n, opt.target_gap));
          row.saved_moments = std::move(G);
          ++fast_count;
        }
      }
      guard_radius(k) = radius;
      if (fast_count && mamis_guard_replay(guarded_log_weights,
                                         opt.mamis_stage_minimum_ess_fraction, radius)) {
        for (std::size_t i = 0; i < count; ++i) {
          if (i % 64 == 0) Rcpp::checkUserInterrupt();
          auto& row = prepared[i];
          if (row.saved_moments.is_empty()) continue;
          lambda_solver(row.saved_moments, nu, opt, wk);
          const double previous_prior = row.target.log_prior;
          SamplingTargetEvaluation checked;
          checked.in_parameter_domain = checked.moments_valid = checked.inner_attempted = true;
          const LogPriorFun cached_prior = [previous_prior](const arma::vec&) {
            return previous_prior;
          };
          const auto& replay_prior = std::isfinite(row.target.empirical_likelihood_objective)
            ? cached_prior : log_prior;
          complete_sampling_target(beta_draws.col(offset+i), row.saved_moments, nu,
            wk.converged, wk.lam, wk.thresh, replay_prior, true, checked);
          if (!checked.inner_converged && row.target.target_finite) {
            // Keep certified weights when the IPM replay fails.
            ++guard_restored_points(k);
          } else {
            row.target = std::move(checked);
          }
          ++guard_replay_points(k);
        }
      }
      for (std::size_t i = 0; i < count; ++i)
        record_target(offset + i, beta_draws.col(offset + i), prepared[i].target);
      offset += count;
    } else if (batch_workspaces.empty() || Nk(k) < 2) {
      for (std::size_t i=0; i<Nk(k); ++i, ++offset) {
        beta = arma::mvnrnd(mean, proposal_scale) *
          std::sqrt(df / arma::chi2rnd(df)) + mu;
        beta_draws.col(offset) = beta;
        const SamplingTargetEvaluation evaluated = evaluate_sampling_target(
          beta, static_cast<arma::uword>(n), r, g_fun, nu, opt,
          lambda_solver, log_prior, wk
        );
        record_target(offset, beta, evaluated);
      }
    } else {
      for (std::size_t begin = 0; begin < Nk(k); begin += batch_capacity) {
        Rcpp::checkUserInterrupt();
        const std::size_t count = std::min<std::size_t>(batch_capacity, Nk(k) - begin);
        std::vector<MamisBatchDraw> batch(count);
        for (std::size_t i = 0; i < count; ++i) {
          // Draw and evaluate R callbacks in order on the caller.
          beta = arma::mvnrnd(mean, proposal_scale) *
            std::sqrt(df / arma::chi2rnd(df)) + mu;
          beta_draws.col(offset + i) = beta;
          batch[i].moments = prepare_sampling_moments(
            beta, static_cast<arma::uword>(n), r, g_fun, opt, batch[i].target
          );
        }
        const int used = mamis_solve_batch(
          batch, batch_workspaces, wk, nu, opt, lambda_solver
        );
        stage_mamis_batch_workers[k] = std::max(stage_mamis_batch_workers[k], used);
        for (std::size_t i = 0; i < count; ++i) {
          auto& draw = batch[i];
          const arma::vec parameter = beta_draws.col(offset + i);
          if (draw.target.inner_attempted) {
            complete_sampling_target(parameter, draw.moments, nu,
              draw.inner_converged, draw.multiplier, draw.inner_threshold,
              log_prior, true, draw.target);
          }
          record_target(offset + i, parameter, draw.target);
        }
        offset += count;
      }
    }
    stage_sec[k] = clk.toc();
    arma::mat beta_Nk = beta_draws.cols(offset-Nk(k), offset-1);
    const arma::vec stage_log_weight =
      log_weight.subvec(offset - Nk(k), offset - 1);
    arma::vec weight_Nk;
    double stage_shift = -arma::datum::inf;
    const bool stage_weights_are_valid = stabilized_exponential_weights(
      stage_log_weight, weight_Nk, stage_shift
    );
    stage_weights_valid(k) = stage_weights_are_valid;
    stage_log_weight_shift(k) = stage_shift;
    deno_Nk = arma::accu(weight_Nk);
    stage_positive_weights(k) = arma::accu(weight_Nk > 0.0);
    stage_weight_ess(k) = importance_ess(weight_Nk);
    stage_maximum_normalized_weight(k) =
      maximum_normalized_weight(weight_Nk);
    stage_weight_entropy(k) = normalized_weight_entropy(weight_Nk);
    stage_entropy_ess(k) = std::isfinite(stage_weight_entropy(k)) ?
      std::exp(stage_weight_entropy(k)) : NA_REAL;
    const double stage_ess_fraction = std::isfinite(stage_weight_ess(k)) ?
      stage_weight_ess(k) / static_cast<double>(Nk(k)) : NA_REAL;
    const bool stage_is_degenerate = !stage_weights_are_valid ||
      !std::isfinite(stage_ess_fraction) ||
      stage_ess_fraction < opt.mamis_stage_minimum_ess_fraction;
    stage_weight_degenerate(k) = stage_is_degenerate;
    consecutive_degenerate_stages = stage_is_degenerate ?
      consecutive_degenerate_stages + 1 : 0;
    stage_consecutive_degenerate(k) = consecutive_degenerate_stages;
    maximum_consecutive_degenerate_stages = std::max(
      maximum_consecutive_degenerate_stages,
      consecutive_degenerate_stages
    );
    if (!persistent_weight_degeneracy &&
        consecutive_degenerate_stages >= opt.mamis_degeneracy_patience) {
      persistent_weight_degeneracy = true;
      degeneracy_trigger_stage = k + 1;
      const std::string message =
        "MAMIS importance weights remained degenerate for the configured "
        "number of consecutive stages.";
      if (opt.mamis_degeneracy_action == "stop") {
        Rcpp::stop(message);
      }
      Rcpp::warning(message);
    }

    MU.col(k+1) = mu;
    SIG.slice(k+1) = Sig;

    if(stage_weights_are_valid){
      const arma::vec previous_mu = mu;
      const arma::mat previous_covariance = Sig;
      mu = (beta_Nk * weight_Nk) / deno_Nk;

      arma::mat centered = beta_Nk.each_col() - mu;
      centered.each_row() %= arma::sqrt(weight_Nk).t();
      const arma::mat covariance_candidate =
        (centered * centered.t()) / deno_Nk + eps;
      const CovarianceRecovery recovery = recover_mamis_covariance(
        covariance_candidate, previous_covariance, opt.eps_cov,
        opt.mamis_covariance_condition_limit
      );
      stage_covariance_update_valid(k) = recovery.valid;
      stage_covariance_eigenvalue_repaired(k) =
        recovery.eigenvalue_repair;
      stage_covariance_additional_ridge(k) = recovery.additional_ridge;
      stage_covariance_fallback_previous(k) = recovery.fallback_previous;
      stage_covariance_ridge_added(k) = recovery.ridge_added;
      stage_covariance_recovery[k] = recovery.action;
      if (recovery.valid) {
        stage_update_applied(k) = 1;
        Sig = recovery.covariance;
        MU.col(k+1) = mu;
        SIG.slice(k+1) = Sig;
      } else {
        mu = previous_mu;
        MU.col(k+1) = mu;
        SIG.slice(k+1) = previous_covariance;
      }
    }
    if (verbose){
      Rcpp::Rcout << "Stage " << k
                  << "  Nk=" << Nk(k)
                  << "  time=" << stage_sec[k] << " s\n";
    }

  }
  clk.tic();
  for(std::size_t k = 0; k<K_iter; ++k){
    LOG_DENO.col(k) = std::log(static_cast<double>(Nk(k))) +
      log_dmt_mat(
        beta_draws, MU.col(k),
        student_scale_from_covariance(SIG.slice(k), df), df
      );
  }
  arma::vec log_mixture(S_K, arma::fill::value(-arma::datum::inf));
  for (arma::uword i = 0; i < S_K; ++i) {
    log_mixture(i) = log_sum_exp_row(LOG_DENO, i) - std::log(S_K);
  }
  const arma::vec final_log_weight = log_pos - log_mixture;
  arma::vec final_weight;
  double final_log_weight_shift = -arma::datum::inf;
  const bool weights_valid = stabilized_exponential_weights(
    final_log_weight, final_weight, final_log_weight_shift
  );
  double w_norm = arma::accu(final_weight);
  if(weights_valid){
    beta = beta_draws * final_weight / w_norm;
  }
  else beta = mu;
  const double final_weight_seconds = clk.toc();

  const SamplingTargetEvaluation endpoint = evaluate_sampling_target(
    beta, static_cast<arma::uword>(n), r, g_fun, nu, opt,
    lambda_solver, log_prior, wk, false
  );
  inner_calls += endpoint.inner_attempted;
  const double final_weight_ess = importance_ess(final_weight);
  const double final_ess_fraction = std::isfinite(final_weight_ess) ?
    final_weight_ess / static_cast<double>(S_K) : NA_REAL;
  std::string status = "completed";
  if (!weights_valid) status = "invalid_importance_weights";
  else if (!endpoint.inner_converged) status = "final_inner_failure";
  else if (!endpoint.target_finite) status = "final_target_failure";
  Rcpp::List diagnostics;
  diagnostics["sampling_contract_version"] = "1.3";
  diagnostics["sampler_completed"] = true;
  append_final_inner_diagnostics(diagnostics, wk);
  diagnostics["final_inner_solver_converged"] = endpoint.inner_converged;
  diagnostics["final_inner_kkt_passed"] = endpoint.inner_converged;
  diagnostics["final_inner_domain_valid"] =
    endpoint.inner_converged && wk.domain_valid;
  diagnostics["final_target_status"] = endpoint.status;
  diagnostics["final_target_valid"] = endpoint.target_finite;
  diagnostics["inner_calls"] = static_cast<int>(inner_calls);
  diagnostics["inner_solver_failures"] = static_cast<int>(inner_failures);
  diagnostics["domain_rejections"] = static_cast<int>(domain_rejections);
  diagnostics["prior_zero_draws"] = static_cast<int>(prior_zero_draws);
  diagnostics["invalid_moment_evaluations"] =
    static_cast<int>(invalid_moment_evaluations);
  diagnostics["nonfinite_target_evaluations"] =
    static_cast<int>(nonfinite_target_evaluations);
  diagnostics["stage_draws"] = Nk;
  diagnostics["stage_inner_failures"] = stage_inner_failures;
  diagnostics["stage_domain_rejections"] = stage_domain_rejections;
  diagnostics["stage_positive_weights"] = stage_positive_weights;
  diagnostics["stage_weights_valid"] = stage_weights_valid;
  diagnostics["stage_update_applied"] = stage_update_applied;
  diagnostics["stage_weight_degenerate"] = stage_weight_degenerate;
  diagnostics["stage_consecutive_degenerate"] =
    stage_consecutive_degenerate;
  diagnostics["stage_weight_ess"] = stage_weight_ess;
  diagnostics["stage_maximum_normalized_weight"] =
    stage_maximum_normalized_weight;
  diagnostics["stage_weight_entropy"] = stage_weight_entropy;
  diagnostics["stage_entropy_ess"] = stage_entropy_ess;
  diagnostics["stage_log_weight_shift"] = stage_log_weight_shift;
  diagnostics["stage_covariance_min_eigenvalue"] =
    stage_covariance_min_eigenvalue;
  diagnostics["stage_covariance_condition"] = stage_covariance_condition;
  diagnostics["stage_covariance_update_valid"] =
    stage_covariance_update_valid;
  diagnostics["stage_covariance_eigenvalue_repaired"] =
    stage_covariance_eigenvalue_repaired;
  diagnostics["stage_covariance_additional_ridge"] =
    stage_covariance_additional_ridge;
  diagnostics["stage_covariance_fallback_previous"] =
    stage_covariance_fallback_previous;
  diagnostics["stage_covariance_ridge_added"] =
    stage_covariance_ridge_added;
  diagnostics["stage_covariance_recovery"] =
    Rcpp::wrap(stage_covariance_recovery);
  diagnostics["persistent_weight_degeneracy"] =
    persistent_weight_degeneracy;
  diagnostics["maximum_consecutive_degenerate_stages"] =
    static_cast<int>(maximum_consecutive_degenerate_stages);
  diagnostics["degeneracy_trigger_stage"] =
    static_cast<int>(degeneracy_trigger_stage);
  diagnostics["mamis_stage_minimum_ess_fraction"] =
    opt.mamis_stage_minimum_ess_fraction;
  diagnostics["mamis_degeneracy_patience"] =
    static_cast<int>(opt.mamis_degeneracy_patience);
  diagnostics["mamis_degeneracy_action"] = opt.mamis_degeneracy_action;
  if (certified_multiplier) {
    diagnostics["candidate_attempted"] = static_cast<double>(candidate_counts.attempted);
    diagnostics["candidate_accepted"] = static_cast<double>(candidate_counts.accepted);
    diagnostics["threshold_guard_replay_points"] = guard_replay_points;
    diagnostics["threshold_guard_restored_points"] = guard_restored_points;
    diagnostics["threshold_guard_stock_round"] = guard_stock_round;
    diagnostics["threshold_guard_log_radius"] = guard_radius;
    diagnostics["threshold_guard_prior_supported"] = guard_prior_supported;
  }
  diagnostics["weights_finite"] = weights_valid;
  diagnostics["weight_sum"] = w_norm;
  diagnostics["positive_weights"] =
    static_cast<int>(arma::accu(final_weight > 0.0));
  diagnostics["weight_ess"] = final_weight_ess;
  diagnostics["ess_fraction"] = final_ess_fraction;
  diagnostics["weights_normalized"] = false;
  diagnostics["log_weights_available"] = true;
  diagnostics["log_weight_shift"] = final_log_weight_shift;
  diagnostics["weight_stabilization"] = "max_shift_log_sum_exp";
  diagnostics["parameter_norm"] = opt.beta_norm;
  diagnostics["parameter_bound"] = opt.beta_bound;
  if (opt.sampling_bounds.n_rows) diagnostics["bounds"] = opt.sampling_bounds;
  diagnostics["covariance_regularization"] = opt.eps_cov;
  diagnostics["covariance_condition_limit"] =
    opt.mamis_covariance_condition_limit;
  diagnostics["initial_covariance_scale"] =
    opt.mamis_initial_covariance_scale;
  diagnostics["degrees_of_freedom"] = df;
  diagnostics["proposal_covariance_to_scale_factor"] = covariance_to_scale;
  diagnostics["proposal_covariance_definition"] = "covariance";
  diagnostics["proposal_means"] = MU;
  diagnostics["proposal_covariances"] = SIG;
  diagnostics["inner_route_stage"] = wk.route_stage;
  diagnostics["inner_route_attempts"] =
    static_cast<int>(wk.route_attempts);
  diagnostics["inner_fallback_used"] = wk.fallback_used;
  diagnostics["inner_unbounded"] = wk.unbounded_direction_detected;
  diagnostics["stage_seconds"] = stage_sec;
  diagnostics["mamis_batch_workers"] = stage_mamis_batch_workers;
  if (batch_skip_reason) {
    diagnostics["mamis_batch_skip_reason"] = batch_skip_reason;
  }
  diagnostics["final_weight_seconds"] = final_weight_seconds;
  arma::vec final_lambda = wk.lam;
  if (!endpoint.inner_attempted) {
    final_lambda.set_size(r);
    final_lambda.fill(arma::datum::nan);
  }
  return Rcpp::List::create(
    _["beta_est"] = beta,
    _["lambda"] = final_lambda,
    _["beta_draws"] = beta_draws,
    _["niter"] = static_cast<int>(offset),
    _["weights"]   = final_weight,
    _["log_weights"] = final_log_weight,
    _["converged"] = endpoint.inner_converged &&
      endpoint.target_finite && weights_valid,
    _["status"] = status,
    _["inner_solver_failures"] = static_cast<int>(inner_failures),
    _["inner_route_stage"] = wk.route_stage,
    _["stage_seconds"] = stage_sec,
    _["final_weight_seconds"] = final_weight_seconds,
    _["diagnostics"] = diagnostics,
    _["method"]   = "MAMIS");
}
