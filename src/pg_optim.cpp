#include "pg_optim.h"

#include "profile.h"
#include "parallel_fenv.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct ParallelLinearGradient {
  arma::mat U;
  arma::mat V;
  arma::vec y;
  int planned{1};
  int used{1};
  std::size_t attempts{0};
  std::size_t completions{0};
  std::size_t fallbacks{0};
  bool verified{false};
  bool disabled{false};
  std::string reason{"no_gradient_evaluated"};

  static bool moderate(const arma::vec& x) {
    return !x.empty() && x.is_finite() && arma::abs(x).max() <= 1e50;
  }

  bool fixed_value(const arma::vec& parameter, const arma::vec& lambda,
                   double threshold, double penalty, arma::vec& residual,
                   arma::mat& moments, double& value) const {
#ifdef ARMA_USE_BLAS
    const arma::blas_int n = static_cast<arma::blas_int>(U.n_rows);
    const arma::blas_int p = static_cast<arma::blas_int>(U.n_cols);
    const double one = 1.0, zero = 0.0;
    const char trans = 'N';
    const arma::blas_int stride = 1;
    arma::blas::gemv(&trans, &n, &p, &one, U.memptr(), &n,
                     parameter.memptr(), &stride, &zero, residual.memptr(), &stride);
    residual = y - residual;
    for (arma::uword k = 0; k < V.n_cols; ++k) {
      moments.col(k) = V.col(k) % residual;
    }
    if (!moments.is_finite()) return false;
    const arma::vec prediction = moments * lambda + 1.0;
    if (!prediction.is_finite()) return false;
    value = arma::sum(logstar(prediction, threshold)) - penalty;
    return std::isfinite(value);
#else
    (void) parameter; (void) lambda; (void) threshold; (void) penalty;
    (void) residual; (void) moments; (void) value;
    return false;
#endif
  }

  bool operator()(arma::vec& result, const arma::vec& parameter,
                  const ProfileState& state, double nu, double relative_step,
                  const std::function<void(arma::vec&)>& serial_gradient) {
    if (disabled) {
      ++fallbacks;
      return false;
    }
    ++attempts;
#ifndef ARMA_USE_BLAS
    reason = "native_blas_unavailable";
    disabled = true;
    ++fallbacks;
    return false;
#endif
    if (state.moments.n_rows != U.n_rows || state.moments.n_cols != V.n_cols ||
        state.lambda.n_elem != V.n_cols || parameter.n_elem != U.n_cols ||
        !moderate(parameter) || !moderate(state.lambda) ||
        !std::isfinite(nu) || nu > 1e50 ||
        !std::isfinite(relative_step) || relative_step > 1e50) {
      reason = "native_scale_or_dimension_guard";
      ++fallbacks;
      return false;
    }
#ifdef ARMA_USE_OPENMP
    // Keep logstar sums on the caller if a worker would regroup them.
    if (U.n_rows >= arma::arma_config::mp_threshold) {
      reason = "armadillo_reduction_order";
      disabled = true;
      ++fallbacks;
      return false;
    }
#endif
    // An all-zero multiplier would trivially pass the arithmetic check.
    if (!verified && !arma::any(state.lambda != 0.0)) {
      reason = "no_nonzero_multiplier_preflight";
      ++fallbacks;
      return false;
    }
    const int p = static_cast<int>(parameter.n_elem);
    int wanted = 1;
#ifdef _OPENMP
    if (!omp_in_parallel()) {
      wanted = std::min(planned, std::min(omp_get_num_procs(), omp_get_thread_limit()));
    }
#endif
    wanted = std::min(wanted, p);
    if (wanted < 2) {
      reason = "team_unavailable";
      disabled = true;
      ++fallbacks;
      return false;
    }
    Rcpp::checkUserInterrupt();
    const double threshold = 1.0 / static_cast<double>(U.n_rows);
    const double penalty = static_cast<double>(U.n_rows) * nu * arma::norm(state.lambda, 1);
    // Allocate on the caller before entering a team; workspaces are disjoint.
    std::vector<arma::vec> theta(wanted, parameter);
    std::vector<arma::vec> residual(wanted, arma::vec(U.n_rows, arma::fill::zeros));
    std::vector<arma::mat> moments;
    moments.reserve(wanted);
    for (int t = 0; t < wanted; ++t) {
      moments.emplace_back(V.n_rows, V.n_cols, arma::fill::none);
    }
    std::vector<int> valid(p, 0);
    int active = 1;
#ifdef _OPENMP
    HDELWorkerFloatingEnvironment caller_environment;
    if (!caller_environment.capture()) {
      reason = "native_arithmetic_unavailable";
      disabled = true;
      ++fallbacks;
      return false;
    }
    #pragma omp parallel num_threads(wanted) if(wanted > 1)
#endif
    {
      int thread = 0;
#ifdef _OPENMP
      thread = omp_get_thread_num();
      HDELWorkerFloatingEnvironment previous_environment;
      const bool captured = previous_environment.capture();
      const bool arithmetic_ready = captured && caller_environment.install();
      #pragma omp single
      active = omp_get_num_threads();
      #pragma omp for schedule(static)
#else
      const bool arithmetic_ready = false;
#endif
      for (int j = 0; j < p; ++j) {
        if (!arithmetic_ready) continue;
        auto& t = theta[thread];
        try {
          const double step = relative_step * (1.0 + std::abs(parameter(j)));
          double plus_value = 0.0, minus_value = 0.0;
          t(j) = parameter(j) + step;
          const bool plus = fixed_value(t, state.lambda, threshold, penalty,
                                        residual[thread], moments[thread], plus_value);
          t(j) = parameter(j) - step;
          const bool minus = fixed_value(t, state.lambda, threshold, penalty,
                                         residual[thread], moments[thread], minus_value);
          const double component = (plus_value - minus_value) / (2.0 * step);
          if (plus && minus && std::isfinite(component)) {
            result(j) = component;
            valid[j] = 1;
          }
        } catch (...) {
          // No R call or exception crosses the native worker boundary.
          valid[j] = 0;
        }
        t(j) = parameter(j);
      }
#ifdef _OPENMP
      if (captured) previous_environment.install();
#endif
    }
    if (active < 2 || !std::all_of(valid.begin(), valid.end(), [](int v) { return v == 1; })) {
      reason = active < 2 ? "team_unavailable" : "native_gradient_invalid";
      disabled = true;
      ++fallbacks;
      return false;
    }
    if (!verified) {
      // Accept the native gradient only on exact agreement.
      arma::vec reference(parameter.n_elem, arma::fill::zeros);
      serial_gradient(reference);
      if (!reference.is_finite() || std::memcmp(
            reference.memptr(), result.memptr(), sizeof(double) * result.n_elem) != 0) {
        result = std::move(reference);
        reason = "bitwise_preflight_mismatch";
        disabled = true;
        ++fallbacks;
        return true;
      }
      verified = true;
    }
    reason = "parallel_gradient";
    used = std::max(used, active);
    ++completions;
    return true;
  }
};

Rcpp::List make_diagnostics(const std::string& status,
                            bool converged,
                            const ProfileState& state,
                            const OuterDiagnostics& outer,
                            const ProfileAdapter& profile,
                            std::size_t parameter_dimension,
                            double relative_parameter_change,
                            double relative_objective_change,
                            double accepted_step,
                            std::size_t line_search_evaluations,
                            std::size_t inner_calls,
                            std::size_t inner_failures,
                            std::size_t inner_status_failures,
                            std::size_t inner_warm_start_uses,
                            std::size_t inner_unbounded_failures,
                            std::size_t inner_work_limit_failures,
                            std::size_t objective_rejections,
                            bool inner_call_limit_reached) {
  Rcpp::List out;
  out["status"] = status;
  out["converged"] = converged;
  out["inner_solver_converged"] = state.inner_solver_converged;
  out["inner_kkt_passed"] = state.inner_kkt.passed;
  out["inner_raw_kkt_passed"] = state.inner_kkt.raw_passed;
  out["inner_scale_invariant_kkt_passed"] =
    state.inner_kkt.scale_invariant_passed;
  out["inner_domain_valid"] = state.inner_kkt.domain_valid;
  out["inner_kkt_residual"] = state.inner_kkt.residual;
  out["inner_kkt_threshold"] = state.inner_kkt.threshold;
  out["inner_scale_invariant_kkt_residual"] =
    state.inner_kkt.scale_invariant_residual;
  out["inner_scale_invariant_kkt_threshold"] =
    state.inner_kkt.scale_invariant_threshold;
  out["inner_active_residual"] = state.inner_kkt.active_residual;
  out["inner_inactive_residual"] = state.inner_kkt.inactive_residual;
  out["inner_status"] = state.inner_status;
  out["inner_core_status"] = state.inner_core_status;
  out["inner_route_stage"] = state.inner_route_stage;
  out["inner_route_attempts"] = state.inner_route_attempts;
  out["inner_fallback_used"] = state.inner_fallback_used;
  out["inner_warm_start_uses"] =
    static_cast<int>(inner_warm_start_uses);
  out["inner_unbounded"] = state.inner_unbounded;
  out["inner_boundedness_checked"] = state.inner_boundedness_checked;
  out["inner_boundedness_margin"] = state.inner_boundedness_margin;
  out["multiplier_penalty"] = state.multiplier_penalty;
  out["multiplier_solver"] = state.multiplier_solver;
  out["resolved_multiplier_weights"] =
    state.multiplier_penalty_weights;
  out["outer_penalty_weights"] = profile.penalty.weights();
  out["inner_majorization_iterations"] =
    static_cast<int>(state.inner_majorization_iterations);
  out["inner_majorization_converged"] =
    state.inner_majorization_converged;
  out["inner_work_limit_reached"] = state.inner_work_limit_reached;
  out["inner_majorization_monotone"] = state.inner_majorization_monotone;
  out["inner_majorization_parameter_change"] =
    state.inner_majorization_parameter_change;
  out["inner_majorization_objective_change"] =
    state.inner_majorization_objective_change;
  out["inner_majorization_objective_path"] =
    state.inner_majorization_objective_path;
  out["inner_zero_cleanup_attempted"] =
    state.inner_zero_cleanup_attempted;
  out["inner_zero_cleanup_accepted"] =
    state.inner_zero_cleanup_accepted;
  out["inner_zero_cleanup_count"] =
    static_cast<int>(state.inner_zero_cleanup_count);
  out["inner_zero_cleanup_max_abs"] =
    state.inner_zero_cleanup_max_abs;
  out["inner_zero_cleanup_objective_change"] =
    state.inner_zero_cleanup_objective_change;
  out["inner_active_polish_attempted"] =
    state.inner_active_polish_attempted;
  out["inner_active_polish_accepted"] =
    state.inner_active_polish_accepted;
  out["inner_active_polish_converged"] =
    state.inner_active_polish_converged;
  out["inner_active_polish_iterations"] =
    static_cast<int>(state.inner_active_polish_iterations);
  out["inner_active_polish_initial_residual"] =
    state.inner_active_polish_initial_residual;
  out["inner_active_polish_final_residual"] =
    state.inner_active_polish_final_residual;
  out["inner_active_polish_objective_change"] =
    state.inner_active_polish_objective_change;
  out["inner_active_polish_status"] = state.inner_active_polish_status;
  out["outer_stationarity_passed"] = outer.passed;
  out["full_stationarity_assessed"] = true;
  out["outer_stationarity_residual"] = outer.residual;
  out["outer_stationarity_threshold"] = outer.threshold;
  out["outer_active_residual"] = outer.active_residual;
  out["outer_inactive_residual"] = outer.inactive_residual;
  out["outer_proximal_mapping_residual"] =
    outer.proximal_mapping_residual;
  out["outer_diagnostic_step"] = outer.diagnostic_step;
  out["relative_parameter_change"] = relative_parameter_change;
  out["relative_objective_change"] = relative_objective_change;
  out["parameter_projection_residual"] = outer.projection_residual;
  out["parameter_space"] = outer.parameter_space;
  out["accepted_step"] = accepted_step;
  out["line_search_evaluations"] = line_search_evaluations;
  out["inner_calls"] = inner_calls;
  out["inner_failures"] = inner_failures;
  out["inner_solver_status_failures"] = inner_status_failures;
  out["inner_unbounded_failures"] = inner_unbounded_failures;
  out["inner_work_limit_failures"] = inner_work_limit_failures;
  out["objective_rejections"] = objective_rejections;
  out["inner_call_limit_reached"] = inner_call_limit_reached;
  out["sample_size"] = static_cast<int>(state.moments.n_rows);
  out["parameter_dimension"] = static_cast<int>(parameter_dimension);
  out["moment_dimension"] = static_cast<int>(state.lambda.n_elem);
  out["profile_contract_version"] = "1.1";
  out["profile_name"] = profile.name;
  out["profile_stage"] = profile.stage;
  out["outer_penalty"] = profile.penalty.name();
  out["profile"] = profile.descriptor(true);
  return out;
}

}  // namespace

Rcpp::List ProfiledProximalGradientOptimizer(
    const arma::vec& initial_parameter,
    const ProfileAdapter& unconstrained,
    double nu,
    const SolverOpts& opt,
    LambdaSolver lambda_solver,
    const std::string& method,
    bool verbose) {
  if (initial_parameter.n_elem == 0 || !initial_parameter.is_finite() ||
      nu < 0.0 || !std::isfinite(nu) || method.empty()) {
    Rcpp::stop("Invalid input to the profiled proximal-gradient optimizer.");
  }

  ProfileAdapter bounded;
  if (std::isfinite(opt.parameter_box)) {
    bounded = unconstrained;
    bounded.parameter_bound = opt.parameter_box;
    bounded.parameter_space = "bounded_box";
  }
  const ProfileAdapter& profile = std::isfinite(opt.parameter_box) ? bounded : unconstrained;
  arma::vec theta = initial_parameter;
  profile.validate_parameter(theta);
  const arma::mat initial_moments = profile.moment_matrix(theta);
  const double n = static_cast<double>(initial_moments.n_rows);
  IPMWorkspace workspace(initial_moments.n_rows, initial_moments.n_cols);

  const std::size_t iteration_limit = opt.max_iter > 0 ? opt.max_iter : 500;
  const std::size_t accelerator_limit =
    opt.pg_accelerator == "bounded_normalized" ?
    opt.pg_accelerator_max_iter : 0;
  arma::mat theta_path(
    theta.n_elem, iteration_limit + accelerator_limit + 1, arma::fill::zeros
  );
  arma::vec objective_path(
    iteration_limit + accelerator_limit + 1, arma::fill::zeros
  );
  theta_path.col(0) = theta;

  std::size_t inner_calls = 1;
  std::size_t inner_failures = 0;
  std::size_t inner_status_failures = 0;
  std::size_t inner_warm_start_uses = 0;
  std::size_t inner_unbounded_failures = 0;
  std::size_t inner_work_limit_failures = 0;
  std::size_t objective_rejections = 0;
  std::size_t line_search_evaluations = 0;
  std::size_t completed = 0;
  double relative_parameter_change = std::numeric_limits<double>::infinity();
  double relative_objective_change = std::numeric_limits<double>::infinity();
  double accepted_step = 0.0;
  bool converged = false;
  bool inner_call_limit_reached = false;
  std::string status = "max_iterations";
  std::string accelerator_status = accelerator_limit ? "not_started" : "not_requested";
  std::size_t accelerator_completed = 0;
  std::size_t accelerator_failures = 0;
  double accelerator_step_min = std::numeric_limits<double>::infinity();
  double accelerator_step_max = 0.0;
  arma::vec correction_relative_metric(theta.n_elem, arma::fill::ones);
  bool correction_metric_available = opt.pg_correction_metric == "identity";
  std::string correction_metric_status =
    correction_metric_available ? "identity" : "not_available";
  std::size_t last_backtracks = 0;
  std::size_t clean_acceptance_streak = 0;
  std::size_t controlled_growth_attempts = 0;
  std::size_t controlled_growth_acceptances = 0;
  std::size_t safeguard_refresh_attempts = 0;
  std::size_t safeguard_refresh_acceptances = 0;
  std::size_t safeguard_failure_retries = 0;
  std::size_t safeguard_failure_recoveries = 0;
  std::size_t nonfinite_line_search_candidates = 0;
  std::size_t checks_without_stationarity_improvement = 0;
  double best_stationarity_residual =
    std::numeric_limits<double>::infinity();
  std::string line_search_terminal_reason = "not_applicable";
  std::vector<int> trace_iteration;
  std::vector<std::string> trace_phase;
  std::vector<double> trace_objective;
  std::vector<double> trace_stationarity;
  std::vector<double> trace_stationarity_threshold;
  std::vector<double> trace_accepted_step;
  std::vector<int> trace_backtracks;
  std::vector<int> trace_inner_calls;
  std::vector<int> trace_line_search_evaluations;
  std::vector<int> trace_objective_rejections;
  std::vector<double> trace_relative_parameter_change;
  std::vector<double> trace_relative_objective_change;
  ProfileState current = evaluate_profile(
    theta, profile, nu, opt, lambda_solver, workspace
  );

  auto append_outer_trace = [&](std::size_t correction_iteration,
                                const std::string& phase,
                                const OuterDiagnostics& diagnostics) {
    trace_iteration.push_back(static_cast<int>(correction_iteration));
    trace_phase.push_back(phase);
    trace_objective.push_back(current.total_objective);
    trace_stationarity.push_back(diagnostics.residual);
    trace_stationarity_threshold.push_back(diagnostics.threshold);
    trace_accepted_step.push_back(accepted_step);
    trace_backtracks.push_back(static_cast<int>(last_backtracks));
    trace_inner_calls.push_back(static_cast<int>(inner_calls));
    trace_line_search_evaluations.push_back(
      static_cast<int>(line_search_evaluations)
    );
    trace_objective_rejections.push_back(
      static_cast<int>(objective_rejections)
    );
    trace_relative_parameter_change.push_back(relative_parameter_change);
    trace_relative_objective_change.push_back(relative_objective_change);
  };

  objective_path(0) = current.total_objective;
  inner_warm_start_uses += current.inner_warm_start_uses;
  if (!current.inner_solver_converged) ++inner_status_failures;
  if (!current.inner_solver_converged || !current.inner_kkt.passed) {
    ++inner_failures;
    if (current.inner_unbounded) {
      ++inner_unbounded_failures;
      status = "initial_inner_unbounded";
    } else if (current.inner_work_limit_reached) {
      ++inner_work_limit_failures;
      status = "initial_inner_work_limit";
    } else {
      status = "initial_inner_failure";
    }
  }

  arma::vec gradient(theta.n_elem, arma::fill::zeros);
  OuterDiagnostics outer;
  outer.parameter_space = profile.parameter_space;
  outer.projection_residual = profile.projection_residual(theta);

  if (status == "max_iterations" && accelerator_limit > 0) {
    accelerator_status = "running";
    arma::vec first_moment(theta.n_elem, arma::fill::zeros);
    arma::vec second_moment(theta.n_elem, arma::fill::zeros);
    for (std::size_t iteration = 0; iteration < accelerator_limit; ++iteration) {
      gradient = profile_envelope_gradient(
        theta, current, profile, nu, opt.pg_fd_relative
      );
      if (!gradient.is_finite()) {
        accelerator_status = "nonfinite_gradient";
        ++accelerator_failures;
        break;
      }

      first_moment = opt.pg_accelerator_beta1 * first_moment +
        (1.0 - opt.pg_accelerator_beta1) * gradient;
      second_moment = opt.pg_accelerator_beta2 * second_moment +
        (1.0 - opt.pg_accelerator_beta2) * (gradient % gradient);
      const double first_correction =
        1.0 - std::pow(opt.pg_accelerator_beta1, iteration + 1);
      const double second_correction =
        1.0 - std::pow(opt.pg_accelerator_beta2, iteration + 1);
      const arma::vec first_hat = first_moment / first_correction;
      const arma::vec second_hat = second_moment / second_correction;
      const arma::vec raw_steps = opt.pg_accelerator_learning_rate /
        (arma::sqrt(second_hat) + opt.pg_accelerator_epsilon);
      double center = arma::median(raw_steps);
      if (!(center > 0.0) || !std::isfinite(center)) {
        center = opt.pg_accelerator_learning_rate;
      }
      arma::vec relative = raw_steps / center;
      relative.transform([&](double value) {
        return std::min(
          opt.pg_accelerator_clip,
          std::max(1.0 / opt.pg_accelerator_clip, value)
        );
      });
      const arma::vec steps = opt.pg_accelerator_learning_rate * relative;
      accelerator_step_min = std::min(accelerator_step_min, steps.min());
      accelerator_step_max = std::max(accelerator_step_max, steps.max());
      const arma::vec candidate_theta = profile.proximal_step(
        theta - steps % first_hat, steps, n
      );
      if (!candidate_theta.is_finite()) {
        accelerator_status = "nonfinite_candidate";
        ++accelerator_failures;
        break;
      }
      if (inner_calls >= opt.pg_max_inner_calls) {
        inner_call_limit_reached = true;
        status = "inner_call_limit";
        accelerator_status = "inner_call_limit";
        break;
      }

      ProfileState candidate = evaluate_profile(
        candidate_theta, profile, nu, opt, lambda_solver, workspace
      );
      ++inner_calls;
      inner_warm_start_uses += candidate.inner_warm_start_uses;
      if (!candidate.inner_solver_converged) ++inner_status_failures;
      if (!candidate.inner_solver_converged || !candidate.inner_kkt.passed) {
        ++inner_failures;
        ++accelerator_failures;
        if (candidate.inner_unbounded) ++inner_unbounded_failures;
        if (candidate.inner_work_limit_reached) ++inner_work_limit_failures;
        accelerator_status = candidate.inner_unbounded ?
          "inner_unbounded" :
          (candidate.inner_work_limit_reached ?
             "inner_work_limit" : "inner_failure");
        break;
      }

      const double previous_objective = current.total_objective;
      const arma::vec previous_theta = theta;
      if (opt.pg_correction_metric == "frozen_accelerator") {
        correction_relative_metric = relative;
        correction_metric_available = true;
        correction_metric_status = "frozen_from_accelerator";
      }
      theta = candidate_theta;
      current = candidate;
      ++completed;
      ++accelerator_completed;
      theta_path.col(completed) = theta;
      objective_path(completed) = current.total_objective;
      relative_parameter_change = arma::max(arma::abs(theta - previous_theta)) /
        std::max(1.0, arma::max(arma::abs(previous_theta)));
      relative_objective_change = std::abs(
        current.total_objective - previous_objective
      ) / std::max(1.0, std::abs(previous_objective));
    }
    if (accelerator_completed == accelerator_limit) {
      accelerator_status = "completed";
    }
  }

  if (status == "max_iterations" &&
      opt.pg_correction_metric == "frozen_accelerator" &&
      !correction_metric_available) {
    status = "correction_metric_unavailable";
  }

  if (status == "max_iterations") {
    for (std::size_t iteration = 0; iteration < iteration_limit; ++iteration) {
      gradient = profile_envelope_gradient(
        theta, current, profile, nu, opt.pg_fd_relative
      );
      if (!gradient.is_finite()) {
        status = "nonfinite_gradient";
        break;
      }
      outer = profile_outer_diagnostics(theta, gradient, profile, n, opt);
      const std::size_t correction_iteration =
        completed - accelerator_completed;
      if (correction_iteration == 0 ||
          correction_iteration % opt.pg_trace_interval == 0) {
        append_outer_trace(
          correction_iteration, "stationarity_correction", outer
        );
      }

      if (completed > 0 && current.inner_kkt.passed && outer.passed &&
          relative_parameter_change <= opt.pg_param_tol &&
          relative_objective_change <= opt.pg_objective_tol) {
        converged = true;
        status = "converged";
        break;
      }

      const bool safeguarded_step =
        opt.pg_step_initialization == "safeguarded";
      const bool controlled_step = safeguarded_step ||
        opt.pg_step_initialization == "controlled";
      if (std::isfinite(outer.residual)) {
        const bool first_stationarity_check =
          !std::isfinite(best_stationarity_residual);
        const bool meaningful_improvement = first_stationarity_check ||
          outer.residual < best_stationarity_residual *
            (1.0 - opt.pg_safeguard_improvement_tol);
        if (meaningful_improvement) {
          best_stationarity_residual = outer.residual;
          checks_without_stationarity_improvement = 0;
        } else {
          ++checks_without_stationarity_improvement;
        }
      }

      bool accepted = false;
      std::size_t valid_inner_candidates = 0;
      std::size_t unbounded_candidates = 0;
      std::size_t work_limit_candidates = 0;
      std::size_t nonfinite_candidates_this_search = 0;
      std::size_t accepted_backtracks = 0;
      bool controlled_growth_attempted = false;
      bool safeguard_refresh_attempted = false;
      bool last_attempt_minimum_step = false;
      bool last_attempt_backtrack_limit = false;
      double step = opt.pg_initial_step;
      if (opt.pg_step_initialization == "previous" &&
          accepted_step > 0.0 && std::isfinite(accepted_step)) {
        step = std::min(
          opt.pg_initial_step, accepted_step / opt.pg_backtrack
        );
      } else if (controlled_step &&
                 accepted_step > 0.0 && std::isfinite(accepted_step)) {
        step = accepted_step;
        if (safeguarded_step &&
            checks_without_stationarity_improvement >=
              opt.pg_safeguard_refresh_interval &&
            accepted_step < opt.pg_initial_step) {
          step = opt.pg_initial_step;
          safeguard_refresh_attempted = true;
          ++safeguard_refresh_attempts;
          checks_without_stationarity_improvement = 0;
        } else if (clean_acceptance_streak >=
                   opt.pg_step_growth_interval) {
          const double expanded = std::min(
            opt.pg_initial_step, accepted_step / opt.pg_backtrack
          );
          if (expanded > accepted_step) {
            step = expanded;
            controlled_growth_attempted = true;
            ++controlled_growth_attempts;
          }
        }
      }
      arma::vec candidate_theta;
      ProfileState candidate;
      auto run_backtracking = [&](double starting_step) {
        step = starting_step;
        std::size_t attempts = 0;
        last_attempt_minimum_step = false;
        last_attempt_backtrack_limit = false;
        for (std::size_t backtrack = 0;
             backtrack < opt.pg_max_backtrack && step >= opt.pg_min_step;
             ++backtrack) {
          ++attempts;
          const arma::vec coordinate_steps =
            step * correction_relative_metric;
          candidate_theta = profile.proximal_step(
            theta - coordinate_steps % gradient, coordinate_steps, n
          );
          if (!candidate_theta.is_finite()) {
            ++nonfinite_line_search_candidates;
            ++nonfinite_candidates_this_search;
            step *= opt.pg_backtrack;
            continue;
          }

          if (inner_calls >= opt.pg_max_inner_calls) {
            inner_call_limit_reached = true;
            break;
          }

          candidate = evaluate_profile(
            candidate_theta, profile, nu, opt, lambda_solver, workspace
          );
          ++inner_calls;
          ++line_search_evaluations;
          inner_warm_start_uses += candidate.inner_warm_start_uses;
          if (!candidate.inner_solver_converged) ++inner_status_failures;
          if (!candidate.inner_solver_converged || !candidate.inner_kkt.passed) {
            ++inner_failures;
            if (candidate.inner_unbounded) {
              ++inner_unbounded_failures;
              ++unbounded_candidates;
            }
            if (candidate.inner_work_limit_reached) {
              ++inner_work_limit_failures;
              ++work_limit_candidates;
            }
            step *= opt.pg_backtrack;
            continue;
          }
          ++valid_inner_candidates;

          const arma::vec difference = candidate_theta - theta;
          const double metric_squared_norm = arma::sum(
            arma::square(difference) / coordinate_steps
          );
          const double required = current.total_objective -
            0.5 * opt.pg_sufficient_decrease * metric_squared_norm;
          if (std::isfinite(candidate.total_objective) &&
              candidate.total_objective <= required) {
            accepted_backtracks = backtrack;
            return true;
          }
          ++objective_rejections;
          step *= opt.pg_backtrack;
        }
        last_attempt_minimum_step = step < opt.pg_min_step;
        last_attempt_backtrack_limit = attempts >= opt.pg_max_backtrack;
        return false;
      };

      const double primary_start_step = step;
      accepted = run_backtracking(primary_start_step);
      if (!accepted && safeguarded_step && !inner_call_limit_reached &&
          valid_inner_candidates > 0 &&
          primary_start_step < opt.pg_initial_step) {
        ++safeguard_failure_retries;
        accepted = run_backtracking(opt.pg_initial_step);
        if (accepted) ++safeguard_failure_recoveries;
      }

      if (!accepted) {
        if (inner_call_limit_reached) {
          status = "inner_call_limit";
          line_search_terminal_reason = "inner_call_limit";
        } else if (valid_inner_candidates == 0 &&
                   unbounded_candidates > 0) {
          status = "line_search_inner_unbounded";
          line_search_terminal_reason = "no_bounded_inner_candidate";
        } else if (valid_inner_candidates == 0 &&
                   work_limit_candidates > 0) {
          status = "line_search_inner_work_limit";
          line_search_terminal_reason = "inner_work_limit";
        } else if (valid_inner_candidates == 0) {
          status = "line_search_inner_failure";
          line_search_terminal_reason =
            nonfinite_candidates_this_search > 0 ?
            "no_finite_candidate" : "no_valid_inner_candidate";
        } else {
          status = "line_search_failed";
          line_search_terminal_reason = last_attempt_minimum_step ?
            "minimum_step_without_sufficient_decrease" :
            (last_attempt_backtrack_limit ?
               "backtrack_limit_without_sufficient_decrease" :
               "no_sufficient_decrease");
        }
        break;
      }

      const double previous_objective = current.total_objective;
      const arma::vec previous_theta = theta;
      theta = candidate_theta;
      current = candidate;
      accepted_step = step;
      last_backtracks = accepted_backtracks;
      if (safeguard_refresh_attempted) {
        ++safeguard_refresh_acceptances;
      }
      if (controlled_step) {
        if (accepted_backtracks == 0) {
          if (controlled_growth_attempted) {
            ++controlled_growth_acceptances;
            clean_acceptance_streak = 1;
          } else {
            ++clean_acceptance_streak;
          }
        } else {
          clean_acceptance_streak = 0;
        }
      }
      ++completed;
      theta_path.col(completed) = theta;
      objective_path(completed) = current.total_objective;
      relative_parameter_change = arma::max(arma::abs(theta - previous_theta)) /
        std::max(1.0, arma::max(arma::abs(previous_theta)));
      relative_objective_change = std::abs(
        current.total_objective - previous_objective
      ) / std::max(1.0, std::abs(previous_objective));

      if (verbose) {
        Rcpp::Rcout << "PG iteration " << completed
                    << ": objective=" << current.total_objective
                    << ", step=" << accepted_step
                    << ", parameter change=" << relative_parameter_change
                    << "\n";
      }
    }
  }

  if (current.inner_solver_converged && current.inner_kkt.passed) {
    gradient = profile_envelope_gradient(
      theta, current, profile, nu, opt.pg_fd_relative
    );
    outer = profile_outer_diagnostics(theta, gradient, profile, n, opt);
    if (!converged && status == "max_iterations" && completed > 0 &&
        outer.passed && relative_parameter_change <= opt.pg_param_tol &&
        relative_objective_change <= opt.pg_objective_tol) {
      converged = true;
      status = "converged";
    }
    append_outer_trace(
      completed - accelerator_completed, "terminal", outer
    );
  }

  Rcpp::List diagnostics = make_diagnostics(
    status, converged, current, outer, profile, theta.n_elem,
    relative_parameter_change,
    relative_objective_change, accepted_step, line_search_evaluations,
    inner_calls, inner_failures, inner_status_failures,
    inner_warm_start_uses, inner_unbounded_failures,
    inner_work_limit_failures, objective_rejections,
    inner_call_limit_reached
  );
  diagnostics["accelerator"] = opt.pg_accelerator;
  diagnostics["accelerator_status"] = accelerator_status;
  diagnostics["accelerator_iterations"] =
    static_cast<int>(accelerator_completed);
  diagnostics["accelerator_failures"] =
    static_cast<int>(accelerator_failures);
  diagnostics["accelerator_step_min"] = accelerator_completed ?
    accelerator_step_min : NA_REAL;
  diagnostics["accelerator_step_max"] = accelerator_completed ?
    accelerator_step_max : NA_REAL;
  diagnostics["stationarity_correction_iterations"] =
    static_cast<int>(completed - accelerator_completed);
  diagnostics["outer_trace_interval"] =
    static_cast<int>(opt.pg_trace_interval);
  diagnostics["step_initialization"] = opt.pg_step_initialization;
  diagnostics["step_growth_interval"] =
    static_cast<int>(opt.pg_step_growth_interval);
  diagnostics["controlled_growth_attempts"] =
    static_cast<int>(controlled_growth_attempts);
  diagnostics["controlled_growth_acceptances"] =
    static_cast<int>(controlled_growth_acceptances);
  diagnostics["safeguard_refresh_interval"] =
    static_cast<int>(opt.pg_safeguard_refresh_interval);
  diagnostics["safeguard_improvement_tolerance"] =
    opt.pg_safeguard_improvement_tol;
  diagnostics["safeguard_refresh_attempts"] =
    static_cast<int>(safeguard_refresh_attempts);
  diagnostics["safeguard_refresh_acceptances"] =
    static_cast<int>(safeguard_refresh_acceptances);
  diagnostics["safeguard_failure_retries"] =
    static_cast<int>(safeguard_failure_retries);
  diagnostics["safeguard_failure_recoveries"] =
    static_cast<int>(safeguard_failure_recoveries);
  diagnostics["line_search_nonfinite_candidates"] =
    static_cast<int>(nonfinite_line_search_candidates);
  diagnostics["line_search_terminal_reason"] =
    line_search_terminal_reason;
  diagnostics["correction_metric"] = opt.pg_correction_metric;
  diagnostics["correction_metric_status"] = correction_metric_status;
  diagnostics["correction_metric_min"] = correction_relative_metric.min();
  diagnostics["correction_metric_max"] = correction_relative_metric.max();
  diagnostics["accepted_coordinate_step_min"] = accepted_step > 0.0 ?
    accepted_step * correction_relative_metric.min() : NA_REAL;
  diagnostics["accepted_coordinate_step_max"] = accepted_step > 0.0 ?
    accepted_step * correction_relative_metric.max() : NA_REAL;
  diagnostics["outer_trace"] = Rcpp::DataFrame::create(
    Rcpp::_ ["iteration"] = trace_iteration,
    Rcpp::_ ["phase"] = trace_phase,
    Rcpp::_ ["objective"] = trace_objective,
    Rcpp::_ ["stationarity_residual"] = trace_stationarity,
    Rcpp::_ ["stationarity_threshold"] = trace_stationarity_threshold,
    Rcpp::_ ["accepted_step"] = trace_accepted_step,
    Rcpp::_ ["backtracks"] = trace_backtracks,
    Rcpp::_ ["inner_calls"] = trace_inner_calls,
    Rcpp::_ ["line_search_evaluations"] =
      trace_line_search_evaluations,
    Rcpp::_ ["objective_rejections"] = trace_objective_rejections,
    Rcpp::_ ["relative_parameter_change"] =
      trace_relative_parameter_change,
    Rcpp::_ ["relative_objective_change"] =
      trace_relative_objective_change
  );

  return Rcpp::List::create(
    Rcpp::_ ["theta"] = theta,
    Rcpp::_ ["theta_iter"] = theta_path.cols(0, completed),
    Rcpp::_ ["val_iter"] = objective_path.head(completed + 1),
    Rcpp::_ ["lambda"] = current.lambda,
    Rcpp::_ ["method"] = method,
    Rcpp::_ ["niter"] = completed,
    Rcpp::_ ["converged"] = converged,
    Rcpp::_ ["status"] = status,
    Rcpp::_ ["diagnostics"] = diagnostics
  );
}

Rcpp::List ProximalGradientOptimizer(const arma::vec& beta0,
                                     MomentFun g_fun,
                                     double nu,
                                     double tau,
                                     const SolverOpts& opt,
                                     LambdaSolver lambda_solver,
                                     MultiplierPenaltyKind multiplier_penalty,
                                     double multiplier_scad_shape,
                                     bool verbose,
                                     Rcpp::RObject gradient_settings) {
  if (tau < 0.0 || !std::isfinite(tau)) {
    Rcpp::stop("Invalid SCAD tuning parameter for the PG optimizer.");
  }
  ProfileAdapter profile = make_correct_specification_profile(
    g_fun, beta0.n_elem, tau, 3.7,
    multiplier_penalty, multiplier_scad_shape
  );
  ParallelLinearGradient threaded;
  if (!gradient_settings.isNULL() &&
      multiplier_penalty == MultiplierPenaltyKind::l1) {
    const Rcpp::List config(gradient_settings);
    threaded.U = Rcpp::as<arma::mat>(config["U"]);
    threaded.V = Rcpp::as<arma::mat>(config["V"]);
    threaded.y = Rcpp::as<arma::vec>(config["y"]);
    threaded.planned = std::max(1, std::min(4, Rcpp::as<int>(config["workers"])));
    const auto blas_max = static_cast<arma::uword>(
      std::numeric_limits<arma::blas_int>::max()
    );
    if (threaded.U.n_rows > 0 && threaded.U.n_cols == beta0.n_elem &&
        threaded.V.n_rows == threaded.U.n_rows && threaded.y.n_elem == threaded.U.n_rows &&
        threaded.V.n_cols > 0 && threaded.U.n_rows <= blas_max &&
        threaded.U.n_cols <= blas_max &&
        threaded.U.n_cols <= static_cast<arma::uword>(std::numeric_limits<int>::max()) &&
        threaded.V.n_elem <= 8 * 1024 * 1024 &&
        threaded.U.is_finite() && threaded.V.is_finite() &&
        arma::abs(threaded.U).max() <= 1e50 && arma::abs(threaded.V).max() <= 1e50 &&
        ParallelLinearGradient::moderate(threaded.y)) {
      profile.fixed_multiplier_gradient = std::ref(threaded);
    } else {
      threaded.reason = "native_input_ineligible";
    }
  }
  Rcpp::List out = ProfiledProximalGradientOptimizer(
    beta0, profile, nu, opt, lambda_solver, "PG", verbose
  );
  if (!gradient_settings.isNULL()) {
    Rcpp::List diagnostics = out["diagnostics"];
    diagnostics["pg_linear_gradient_native"] = Rcpp::List::create(
      Rcpp::_["used_workers"] = threaded.used,
      Rcpp::_["gradient_attempts"] = static_cast<double>(threaded.attempts),
      Rcpp::_["parallel_gradients"] = static_cast<double>(threaded.completions),
      Rcpp::_["fallback_gradients"] = static_cast<double>(threaded.fallbacks),
      Rcpp::_["bitwise_preflight_passed"] = threaded.verified,
      Rcpp::_["reason"] = threaded.reason);
    out["diagnostics"] = diagnostics;
  }
  return out;
}
