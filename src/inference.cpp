// [[Rcpp::depends(RcppArmadillo)]]
#include "inference.h"

#include "ecos_bridge.h"
#include "pg_optim.h"
#include "utils.h"

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <string>
#include <utility>
#include <vector>

using namespace Rcpp;

namespace {

struct ThetaOptimizationResult {
  arma::vec theta;
  bool converged{false};
  std::string status{"not_started"};
  std::size_t iterations{0};
  std::size_t inner_calls{0};
  std::size_t inner_failures{0};
  std::string final_inner_status{"not_started"};
  std::string final_route_stage{"not_started"};
  std::size_t final_route_attempts{0};
  bool final_fallback_used{false};
  bool final_unbounded{false};
  Rcpp::List profile_checks;
  Rcpp::List line_search_recovery;
  arma::vec objective_path;
};

arma::mat mean_moment_jacobian(const arma::vec& theta, MomentFun moment_fun,
                               const arma::mat& current,
                               const arma::uvec& coordinates,
                               const arma::uvec& auxiliary_indices,
                               double eps, double bound = std::numeric_limits<double>::infinity()) {
  arma::mat gradient(current.n_cols, coordinates.n_elem + auxiliary_indices.n_elem,
                     arma::fill::zeros);
  const arma::vec base = arma::mean(current, 0).t();
  for (arma::uword k = 0; k < coordinates.n_elem; ++k) {
    arma::vec point = theta;
    const arma::uword j = coordinates(k);
    point(j) += eps;
    if (point(j) > bound) point(j) = std::max(-bound, theta(j) - eps);
    const double step = point(j) - theta(j);
    const arma::mat perturbed = moment_fun(point);
    if (step == 0.0 || !std::isfinite(step) ||
        perturbed.n_rows != current.n_rows || perturbed.n_cols != current.n_cols ||
        !perturbed.is_finite()) {
      gradient.fill(std::numeric_limits<double>::quiet_NaN());
      return gradient;
    }
    gradient.col(k) = (arma::mean(perturbed, 0).t() - base) / step;
  }
  // Offset derivatives are -1 in their own moments and zero elsewhere.
  for (arma::uword k = 0; k < auxiliary_indices.n_elem; ++k) {
    gradient(auxiliary_indices(k), coordinates.n_elem + k) = -1.0;
  }
  return gradient;
}

double projected_root_floor(const arma::mat& moments) {
  return 64.0 * std::numeric_limits<double>::epsilon() *
    std::max(1.0, arma::abs(moments).max());
}

// In a square, unpenalized projected problem, a sample moment root has
// zero profiled loss. Use it only as a restart candidate; PG must still
// certify the result with the original numerical tolerances.
bool projected_root_start(arma::vec& theta, MomentFun map, double eps, double bound) {
  const arma::uword m = theta.n_elem;
  if (m == 0 || !theta.is_finite()) return false;
  const arma::uvec index = arma::regspace<arma::uvec>(0, m - 1);
  arma::mat moments = map(theta);
  for (int k = 0; k <= 8; ++k) {
    if (moments.n_rows == 0 || moments.n_cols != m ||
        !moments.is_finite()) return false;
    const arma::vec mean = arma::mean(moments, 0).t();
    const double residual = arma::norm(mean, "inf");
    if (!std::isfinite(residual)) return false;
    if (residual <= projected_root_floor(moments)) return true;
    if (k == 8) return false;
    const arma::mat jacobian = mean_moment_jacobian(
      theta, map, moments, index, arma::uvec(), eps, bound
    );
    arma::vec direction;
    if (!jacobian.is_finite() ||
        !(arma::rcond(jacobian) > std::sqrt(std::numeric_limits<double>::epsilon())) ||
        !arma::solve(direction, jacobian, -mean, arma::solve_opts::no_approx) ||
        !direction.is_finite()) return false;

    bool improved = false;
    for (double step = 1.0; step >= 1.0 / 128.0; step *= 0.5) {
      arma::vec trial = theta + step * direction;
      if (!trial.is_finite()) continue;
      if (std::isfinite(bound)) trial = arma::clamp(trial, -bound, bound);
      arma::mat values = map(trial);
      if (values.n_rows != moments.n_rows || values.n_cols != m ||
          !values.is_finite()) continue;
      if (arma::norm(arma::mean(values, 0), "inf") < residual) {
        theta = trial;
        moments = std::move(values);
        improved = true;
        break;
      }
    }
    if (!improved) return false;
  }
  return false;
}

ThetaOptimizationResult optimize_profile_parameter(
    const arma::vec& initial_parameter,
    const arma::mat& transformation,
    const arma::uvec& coordinates,
    const SolverOpts& opt,
    std::size_t n,
    std::size_t p,
    const arma::uvec& misspecified_indices,
    LambdaSolver lambda_solver,
    MomentFun moment_fun,
    bool verbose) {
  ThetaOptimizationResult out;
  out.theta = initial_parameter;
  const std::size_t p_star = initial_parameter.n_elem;
  MomentFun transformed_map = [=](const arma::vec& selected) {
    arma::vec parameter = initial_parameter;
    parameter.elem(coordinates) = selected;
    arma::mat moments = moment_fun(parameter.head(p));
    apply_xi_adjustment(
      moments, parameter.tail(p_star - p), misspecified_indices
    );
    return arma::mat(moments * transformation);
  };

  // Refit only the targets, with neither multiplier nor outer penalties.
  ProfileAdapter profile = make_correct_specification_profile(
    transformed_map, coordinates.n_elem, 0.0
  );
  profile.name = "transformed_interval_profile";
  profile.objective = "unpenalized_transformed_empirical_likelihood";
  Rcpp::List fitted = ProfiledProximalGradientOptimizer(
    initial_parameter.elem(coordinates), profile, 0.0, opt,
    lambda_solver, "PG", verbose
  );
  std::size_t previous_iterations = 0;
  std::size_t previous_calls = 0;
  std::size_t previous_failures = 0;
  out.line_search_recovery = List::create(
    _["attempted"] = false, _["accepted"] = false
  );
  if (Rcpp::as<std::string>(fitted["status"]) == "line_search_failed") {
    const List initial_checks = Rcpp::as<List>(fitted["diagnostics"]);
    const std::size_t used_iterations = Rcpp::as<std::size_t>(fitted["niter"]);
    const std::size_t used_calls = Rcpp::as<std::size_t>(initial_checks["inner_calls"]);
    if (used_iterations < opt.max_iter && used_calls < opt.pg_max_inner_calls &&
        opt.pg_initial_step > opt.pg_min_step) {
      arma::vec candidate = Rcpp::as<arma::vec>(fitted["theta"]);
      out.line_search_recovery["attempted"] = true;
      const bool root_found = projected_root_start(
        candidate, transformed_map, opt.finite_diff_eps, opt.parameter_box
      );
      out.line_search_recovery["root_found"] = root_found;
      if (root_found) {
        SolverOpts remaining = opt;
        remaining.max_iter -= used_iterations;
        remaining.pg_max_inner_calls -= used_calls;
        const LambdaSolver root_solver = [lambda_solver](
            const arma::mat& g, double nu, const SolverOpts& opts,
            SolverWorkspace& base) {
          // At a roundoff-level sample root the concave unpenalized
          // multiplier objective is maximized at lambda = 0.
          if (nu == 0.0 && g.n_elem && g.is_finite()) {
            const double residual = arma::norm(arma::mean(g, 0), "inf");
            if (residual <= projected_root_floor(g)) {
              auto& ws = dynamic_cast<IPMWorkspace&>(base);
              ws.reset(0.0);
              ws.z.ones();
              ws.converged = true;
              ws.domain_valid = true;
              ws.stopping_kkt_residual = residual;
              ws.stop_reason = "projected_moment_root";
              ws.route_stage = "analytic_zero_multiplier";
              return;
            }
          }
          lambda_solver(g, nu, opts, base);
        };
        const List retry = ProfiledProximalGradientOptimizer(
          candidate, profile, 0.0, remaining, root_solver, "PG", verbose
        );
        const List retry_checks = Rcpp::as<List>(retry["diagnostics"]);
        const arma::vec before = Rcpp::as<arma::vec>(fitted["val_iter"]);
        const arma::vec after = Rcpp::as<arma::vec>(retry["val_iter"]);
        // The profiled objective is at least zero because lambda = 0 is
        // always feasible. A stalled IPM estimate can be slightly negative;
        // that estimate is not a valid reference for rejecting a true root.
        const bool objective_ok = after.n_elem && after.is_finite() &&
          std::abs(after.tail(1)(0)) <= 64.0 * std::numeric_limits<double>::epsilon();
        out.line_search_recovery["retry_status"] = retry["status"];
        out.line_search_recovery["objective_ok"] = objective_ok;
        if (Rcpp::as<bool>(retry["converged"]) && objective_ok) {
          previous_iterations = used_iterations;
          previous_calls = used_calls;
          previous_failures = Rcpp::as<std::size_t>(initial_checks["inner_failures"]);
          out.line_search_recovery["accepted"] = true;
          out.line_search_recovery["initial_objective_path"] = before;
          fitted = retry;
        } else {
          previous_iterations = Rcpp::as<std::size_t>(retry["niter"]);
          previous_calls = Rcpp::as<std::size_t>(retry_checks["inner_calls"]);
          previous_failures = Rcpp::as<std::size_t>(retry_checks["inner_failures"]);
        }
      }
    }
  }
  out.theta.elem(coordinates) = Rcpp::as<arma::vec>(fitted["theta"]);
  out.converged = Rcpp::as<bool>(fitted["converged"]);
  out.status = Rcpp::as<std::string>(fitted["status"]);
  out.iterations = previous_iterations + Rcpp::as<std::size_t>(fitted["niter"]);
  out.profile_checks = Rcpp::as<Rcpp::List>(fitted["diagnostics"]);
  out.objective_path = Rcpp::as<arma::vec>(fitted["val_iter"]);
  out.inner_calls = previous_calls +
    Rcpp::as<std::size_t>(out.profile_checks["inner_calls"]);
  out.inner_failures = previous_failures +
    Rcpp::as<std::size_t>(out.profile_checks["inner_failures"]);
  out.final_inner_status =
    Rcpp::as<std::string>(out.profile_checks["inner_status"]);
  out.final_route_stage =
    Rcpp::as<std::string>(out.profile_checks["inner_route_stage"]);
  out.final_route_attempts =
    Rcpp::as<std::size_t>(out.profile_checks["inner_route_attempts"]);
  out.final_fallback_used =
    Rcpp::as<bool>(out.profile_checks["inner_fallback_used"]);
  out.final_unbounded =
    Rcpp::as<bool>(out.profile_checks["inner_unbounded"]);
  if (out.status == "initial_inner_failure") {
    out.status = "inner_solver_failure";
  }
  return out;
}

Rcpp::List interval_result(const arma::mat& intervals,
                           const std::string& status,
                           bool converged,
                           double zeta,
                           Rcpp::List diagnostics) {
  diagnostics["status"] = status;
  return Rcpp::List::create(
    _["ci"] = intervals,
    _["status"] = status,
    _["converged"] = converged,
    _["zeta_eff"] = zeta,
    _["diagnostics"] = diagnostics
  );
}

}  // namespace

Rcpp::List CIs_PPEL(const arma::vec& theta_hat,
                    MomentFun moment_fun,
                    const arma::uvec& index,
                    arma::vec xi,
                    arma::uvec correct_indices,
                    const double& zeta,
                    const double& alpha,
                    const SolverOpts& opt,
                    SEXP ecos_control,
                    LambdaSolver lambda_solver,
                    bool verbose) {
  const std::size_t m = index.n_elem;
  arma::mat intervals(m, 2, arma::fill::value(
    std::numeric_limits<double>::quiet_NaN()
  ));
  Rcpp::List diagnostics;
  diagnostics["contract_version"] = "1.3";
  diagnostics["backend"] = "shared_transformed_profile_inference";
  diagnostics["direction_failures"] = Rcpp::IntegerVector();

  if (m == 0 || theta_hat.n_elem == 0 ||
      !(zeta > 0.0) || !(alpha > 0.0 && alpha < 1.0)) {
    Rcpp::stop("Invalid input to interval inference.");
  }
  if (index.max() >= theta_hat.n_elem) {
    Rcpp::stop("Inference indices are outside the parameter dimension.");
  }
  if (std::isfinite(opt.parameter_box)) {
    diagnostics["parameter_bound"] = opt.parameter_box;
    if (arma::any(arma::abs(theta_hat) >= opt.parameter_box)) {
      return interval_result(intervals, "parameter_boundary_inference_unavailable", false,
                             zeta, diagnostics);
    }
  }

  arma::mat moments = moment_fun(theta_hat);
  if (moments.n_rows == 0 || moments.n_cols == 0 || !moments.is_finite()) {
    Rcpp::stop("The moment function returned an invalid matrix for inference.");
  }
  const std::size_t r = moments.n_cols;
  const std::size_t n = moments.n_rows;
  const std::size_t p = theta_hat.n_elem;
  if (m >= n) {
    return interval_result(intervals, "too_many_interval_targets", false,
                           zeta, diagnostics);
  }
  arma::vec parameter = theta_hat;
  arma::uvec misspecified_indices;

  if (xi.n_elem > 0 || correct_indices.n_elem > 0) {
    if (xi.n_elem + correct_indices.n_elem != r) {
      Rcpp::stop(
        "xi and correct_index must jointly partition the moment coordinates."
      );
    }
    if (correct_indices.n_elem == 0) {
      Rcpp::stop("Structural intervals require some moments without free auxiliary offsets.");
    }
    for (arma::uword k = 0; k < correct_indices.n_elem; ++k) {
      if (correct_indices(k) < 1 || correct_indices(k) > r) {
        Rcpp::stop("correct_index must contain 1-based positions in [1, r].");
      }
      correct_indices(k) -= 1;
    }
    const arma::uvec unique_correct_indices = arma::unique(correct_indices);
    if (unique_correct_indices.n_elem != correct_indices.n_elem) {
      Rcpp::stop("correct_index must not contain duplicates.");
    }
    arma::uvec indicator(r, arma::fill::ones);
    indicator.elem(correct_indices).zeros();
    misspecified_indices = arma::find(indicator == 1);
    parameter = arma::join_vert(theta_hat, xi);
  }
  const std::size_t p_star = parameter.n_elem;

  const arma::uvec all_theta = arma::regspace<arma::uvec>(0, p - 1);
  const arma::mat gradient = mean_moment_jacobian(
    theta_hat, moment_fun, moments, all_theta, misspecified_indices,
    opt.finite_diff_eps, opt.parameter_box
  );
  if (!gradient.is_finite()) {
    diagnostics["status"] = "nonfinite_direction_gradient";
    return interval_result(
      intervals, "nonfinite_direction_gradient", false, zeta, diagnostics
    );
  }

  EcosStaticProblem problem = EcosStaticProblem::prepare(
    gradient, ecos_control
  );
  arma::mat transformation(r, m, arma::fill::zeros);
  std::vector<int> direction_failures;
  std::vector<std::string> direction_failure_messages;
  for (arma::uword k = 0; k < m; ++k) {
    arma::vec target(p_star, arma::fill::zeros);
    target(index(k)) = 1.0;
    arma::vec direction;
    try {
      direction = problem.solve_with_rhs(target, zeta);
    } catch (const std::exception& error) {
      direction_failure_messages.push_back(error.what());
      direction.reset();
    }
    if (direction.n_elem != r || !direction.is_finite()) {
      direction_failures.push_back(static_cast<int>(k + 1));
    } else {
      transformation.col(k) = direction;
    }
  }
  diagnostics["direction_failures"] = direction_failures;
  diagnostics["direction_failure_messages"] = direction_failure_messages;
  const arma::uword direction_rank = arma::rank(transformation);
  diagnostics["direction_rank"] = static_cast<int>(direction_rank);
  diagnostics["transformation"] = transformation;
  arma::mat direction_targets(p_star, m, arma::fill::zeros);
  for (arma::uword k = 0; k < m; ++k) {
    direction_targets(index(k), k) = 1.0;
  }
  const arma::rowvec direction_constraint_residual = arma::max(
    arma::abs(gradient.t() * transformation - direction_targets), 0
  );
  const double direction_constraint_threshold = zeta + std::max(
    1e-6, 100.0 * std::numeric_limits<double>::epsilon() * (1.0 + zeta)
  );
  std::vector<int> direction_constraint_violations;
  for (arma::uword k = 0; k < m; ++k) {
    if (!std::isfinite(direction_constraint_residual(k)) ||
        direction_constraint_residual(k) > direction_constraint_threshold) {
      direction_constraint_violations.push_back(static_cast<int>(k + 1));
    }
  }
  diagnostics["direction_constraint_residual"] =
    direction_constraint_residual;
  diagnostics["direction_constraint_threshold"] =
    direction_constraint_threshold;
  diagnostics["direction_constraint_passed"] =
    direction_constraint_violations.empty();
  diagnostics["direction_constraint_violations"] =
    direction_constraint_violations;
  if (!direction_failures.empty()) {
    const bool infeasible = direction_failure_messages.size() ==
      direction_failures.size() && std::all_of(
        direction_failure_messages.begin(),
        direction_failure_messages.end(),
        [](const std::string& message) {
          return message.find("primal infeasible") != std::string::npos;
        }
      );
    const std::string direction_status = infeasible ?
      "direction_problem_infeasible" : "direction_solver_failure";
    diagnostics["status"] = direction_status;
    return interval_result(
      intervals, direction_status, false, zeta, diagnostics
    );
  }
  if (!direction_constraint_violations.empty()) {
    diagnostics["status"] = "direction_constraint_violation";
    return interval_result(
      intervals, "direction_constraint_violation", false, zeta, diagnostics
    );
  }
  if (direction_rank != m) {
    return interval_result(intervals, "singular_projection", false,
                           zeta, diagnostics);
  }

  const ThetaOptimizationResult optimized = optimize_profile_parameter(
    parameter, transformation, index, opt, n, p,
    misspecified_indices, lambda_solver, moment_fun, verbose
  );
  diagnostics["profile_status"] = optimized.status;
  diagnostics["profile_line_search_recovery"] = optimized.line_search_recovery;
  diagnostics["profile_iterations"] =
    static_cast<int>(optimized.iterations);
  diagnostics["inner_calls"] = static_cast<int>(optimized.inner_calls);
  diagnostics["inner_failures"] =
    static_cast<int>(optimized.inner_failures);
  diagnostics["final_inner_status"] = optimized.final_inner_status;
  diagnostics["final_inner_route_stage"] = optimized.final_route_stage;
  diagnostics["final_inner_route_attempts"] =
    static_cast<int>(optimized.final_route_attempts);
  diagnostics["final_inner_fallback_used"] =
    optimized.final_fallback_used;
  diagnostics["final_inner_unbounded"] = optimized.final_unbounded;
  diagnostics["profile_parameter"] = optimized.theta;
  diagnostics["profile_center"] = arma::vec(optimized.theta.elem(index));
  diagnostics["profile_center_change_l1"] =
    arma::norm(optimized.theta.elem(index) - parameter.elem(index), 1);
  diagnostics["profile_solver"] = "shared_profiled_proximal_gradient";
  diagnostics["profile_stationarity_assessed"] = true;
  diagnostics["profile_checks"] = optimized.profile_checks;
  diagnostics["profile_objective_path"] = optimized.objective_path;
  diagnostics["outer_stationarity_passed"] =
    optimized.profile_checks["outer_stationarity_passed"];
  diagnostics["outer_stationarity_residual"] =
    optimized.profile_checks["outer_stationarity_residual"];
  diagnostics["outer_stationarity_threshold"] =
    optimized.profile_checks["outer_stationarity_threshold"];
  diagnostics["inner_kkt_passed"] = optimized.profile_checks["inner_kkt_passed"];
  diagnostics["inner_kkt_residual"] =
    optimized.profile_checks["inner_kkt_residual"];
  diagnostics["inner_kkt_threshold"] =
    optimized.profile_checks["inner_kkt_threshold"];
  if (!optimized.converged) {
    diagnostics["status"] = optimized.status;
    return interval_result(
      intervals, optimized.status, false, zeta, diagnostics
    );
  }

  parameter.elem(index) = optimized.theta.elem(index);
  if (std::isfinite(opt.parameter_box) &&
      arma::any(arma::abs(parameter.head(p)) >= opt.parameter_box)) {
    return interval_result(intervals, "parameter_boundary_inference_unavailable", false,
                           zeta, diagnostics);
  }
  moments = moment_fun(parameter.head(p));
  if (moments.n_rows != n || moments.n_cols != r || !moments.is_finite()) {
    return interval_result(intervals, "invalid_projected_center_moments",
                           false, zeta, diagnostics);
  }
  // Evaluate both factors at the refitted center with projection and nuisance fixed.
  const arma::mat final_gradient = mean_moment_jacobian(
    parameter.head(p), moment_fun, moments, index, arma::uvec(), opt.finite_diff_eps,
    opt.parameter_box
  );
  const arma::mat D = transformation.t() * final_gradient;
  if (!D.is_finite()) {
    return interval_result(intervals, "nonfinite_projected_jacobian",
                           false, zeta, diagnostics);
  }
  apply_xi_adjustment(
    moments, parameter.tail(p_star - p), misspecified_indices
  );
  const arma::mat transformed_moments = moments * transformation;
  const arma::mat covariance = transformed_moments.t() *
    transformed_moments / static_cast<double>(n);
  diagnostics["projected_jacobian"] = D;
  diagnostics["projected_second_moment"] = covariance;
  if (!covariance.is_finite()) {
    return interval_result(intervals, "nonfinite_projected_covariance",
                           false, zeta, diagnostics);
  }
  const arma::uword covariance_rank = arma::rank(covariance);
  diagnostics["covariance_rank"] = static_cast<int>(covariance_rank);
  arma::mat lower;
  if (covariance_rank != m || !arma::chol(lower, covariance, "lower")) {
    return interval_result(intervals, "singular_projected_covariance",
                           false, zeta, diagnostics);
  }
  const arma::uword jacobian_rank = arma::rank(D);
  diagnostics["information_rank"] = static_cast<int>(jacobian_rank);
  arma::mat factor;
  // With m projected moments and m targets, J^-1 = D^-1 V D^-T.
  // D^-1 chol(V) gives its diagonal square roots from the row norms.
  if (jacobian_rank != m ||
      !arma::solve(factor, D, lower, arma::solve_opts::no_approx) ||
      !factor.is_finite()) {
    return interval_result(intervals, "singular_projected_information",
                           false, zeta, diagnostics);
  }
  const arma::vec standard_errors = arma::sqrt(
    arma::sum(arma::square(factor), 1) / static_cast<double>(n)
  );
  if (!standard_errors.is_finite() || arma::any(standard_errors <= 0.0)) {
    return interval_result(intervals, "invalid_projected_standard_error",
                           false, zeta, diagnostics);
  }
  diagnostics["standard_error"] = standard_errors;

  const double normal_quantile = R::qnorm(alpha / 2.0, 0.0, 1.0, 0, 0);
  for (arma::uword k = 0; k < m; ++k) {
    const double center = optimized.theta(index(k));
    intervals(k, 0) = center - normal_quantile * standard_errors(k);
    intervals(k, 1) = center + normal_quantile * standard_errors(k);
  }

  if (!intervals.is_finite()) {
    intervals.fill(std::numeric_limits<double>::quiet_NaN());
    return interval_result(intervals, "nonfinite_interval_endpoints",
                           false, zeta, diagnostics);
  }
  diagnostics["status"] = "completed";
  return interval_result(intervals, "completed", true, zeta, diagnostics);
}
