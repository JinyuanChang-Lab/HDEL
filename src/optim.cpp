#include "optim.h"

#include "scad.h"
#include "utils.h"

#include <cmath>
#include <limits>
#include <string>

using namespace Rcpp;

namespace {

struct GradOut {
  arma::vec grad;
  arma::uvec prox_index;
  bool inner_success{true};
  std::size_t inner_calls{0};
  std::size_t inner_failures{0};
  std::string inner_status{"not_called"};
};

GradOut finite_diff_grad(const arma::vec& theta,
                         MomentFun g_fun,
                         const arma::uvec& support,
                         double nu,
                         double tau,
                         double n,
                         const SolverOpts& opt,
                         LambdaSolver lambda_solver,
                         const IPMWorkspace& current_workspace,
                         double eps,
                         bool simple_fd) {
  const std::size_t p = theta.n_elem;
  GradOut out;
  out.grad.zeros(p);

  const arma::mat current_moments = g_fun(theta);
  const double current_objective = U_beta(
    current_workspace.lam, current_moments, nu, current_workspace.thresh
  );
  arma::uvec thresholded;

  for (const arma::uword coordinate : support) {
    arma::vec perturbed_theta = theta;
    perturbed_theta(coordinate) += eps;
    const arma::mat perturbed_moments = g_fun(perturbed_theta);
    double perturbed_objective = std::numeric_limits<double>::quiet_NaN();

    if (simple_fd) {
      perturbed_objective = U_beta(
        current_workspace.lam, perturbed_moments, nu,
        current_workspace.thresh
      );
    } else {
      IPMWorkspace perturbed_workspace(
        perturbed_moments.n_rows, perturbed_moments.n_cols
      );
      lambda_solver(perturbed_moments, nu, opt, perturbed_workspace);
      ++out.inner_calls;
      if (!perturbed_workspace.converged) {
        out.inner_success = false;
        ++out.inner_failures;
        out.inner_status = perturbed_workspace.stop_reason;
        out.grad.fill(std::numeric_limits<double>::quiet_NaN());
        return out;
      }
      out.inner_status = perturbed_workspace.stop_reason;
      perturbed_objective = U_beta(
        perturbed_workspace.lam, perturbed_moments, nu,
        perturbed_workspace.thresh
      );
    }

    out.grad(coordinate) =
      (perturbed_objective - current_objective) / eps;
    if (std::abs(theta(coordinate) -
                 opt.learning_rate * out.grad(coordinate)) <=
        n * tau * opt.learning_rate) {
      thresholded = arma::join_cols(
        thresholded, arma::uvec{coordinate}
      );
    }
    out.grad(coordinate) += n * scad_grad(theta(coordinate), tau);
  }

  out.prox_index = thresholded;
  return out;
}

}  // namespace

Rcpp::List Optimizer(const arma::vec& beta0,
                     MomentFun g_fun,
                     double nu,
                     double tau,
                     const SolverOpts& opt,
                     LambdaSolver lambda_solver,
                     bool verbose,
                     bool exact_start) {
  const std::size_t p = beta0.n_elem;
  arma::vec theta = beta0;
  if (!exact_start && arma::all(beta0 == 0.0)) {
    theta += 0.01 * arma::randn<arma::vec>(p);
  }

  arma::mat moments = g_fun(theta);
  if (moments.n_rows == 0 || moments.n_cols == 0 || !moments.is_finite()) {
    Rcpp::stop("The moment function returned an invalid matrix in OPTIM.");
  }
  const std::size_t r = moments.n_cols;
  const double n = static_cast<double>(moments.n_rows);
  const std::size_t iteration_limit = opt.max_iter > 0 ? opt.max_iter : 200;

  arma::mat theta_path(p, iteration_limit + 1, arma::fill::zeros);
  arma::vec objective_path(iteration_limit, arma::fill::zeros);
  theta_path.col(0) = theta;

  arma::vec first_moment(p, arma::fill::zeros);
  arma::vec second_moment(p, arma::fill::zeros);
  IPMWorkspace workspace(moments.n_rows, r);
  arma::uvec support = arma::find(theta != 0.0);

  std::size_t completed = 0;
  std::size_t inner_calls = 0;
  std::size_t inner_failures = 0;
  bool converged = false;
  std::string status = "maximum_iterations";
  std::string failed_inner_status;

  for (std::size_t iteration = 0;
       iteration < iteration_limit; ++iteration) {
    moments = g_fun(theta);
    lambda_solver(moments, nu, opt, workspace);
    ++inner_calls;
    if (!workspace.converged) {
      ++inner_failures;
      failed_inner_status = workspace.stop_reason;
      status = "inner_solver_failure";
      break;
    }

    double objective = U_beta(
      workspace.lam, moments, nu, workspace.thresh
    );
    for (arma::uword j = 0; j < theta.n_elem; ++j) {
      objective += n * scad_penalty(theta(j), tau);
    }
    objective_path(iteration) = objective;

    const GradOut gradient = finite_diff_grad(
      theta, g_fun, support, nu, tau, n, opt, lambda_solver,
      workspace, opt.finite_diff_eps, opt.simple_fd
    );
    inner_calls += gradient.inner_calls;
    inner_failures += gradient.inner_failures;
    if (!gradient.inner_success) {
      failed_inner_status = gradient.inner_status;
      status = "finite_difference_inner_failure";
      break;
    }
    if (!gradient.grad.is_finite()) {
      status = "nonfinite_gradient";
      break;
    }

    if (gradient.prox_index.n_elem > 0) {
      theta.elem(arma::unique(gradient.prox_index)).zeros();
    }
    support = arma::find(theta != 0.0);

    first_moment = opt.mom_beta1 * first_moment +
      (1.0 - opt.mom_beta1) * gradient.grad;
    second_moment = opt.mom_beta2 * second_moment +
      (1.0 - opt.mom_beta2) * arma::square(gradient.grad);
    const double beta1_power = std::pow(opt.mom_beta1, iteration + 1.0);
    const double beta2_power = std::pow(opt.mom_beta2, iteration + 1.0);
    const arma::vec corrected_first = first_moment / (1.0 - beta1_power);
    const arma::vec corrected_second = second_moment / (1.0 - beta2_power);
    const arma::vec step = opt.learning_rate * corrected_first /
      (arma::sqrt(corrected_second) + opt.eps_adam);

    const arma::vec old_theta = theta;
    theta.elem(support) -= step.elem(support);
    ++completed;
    theta_path.col(completed) = theta;

    const double parameter_change = arma::max(arma::abs(theta - old_theta));
    if (verbose && iteration % 50 == 0) {
      Rcpp::Rcout << "OPTIM iteration " << iteration + 1
                  << ": objective=" << objective
                  << ", parameter change=" << parameter_change << "\n";
    }
    if (parameter_change < opt.tolerance) {
      converged = true;
      status = "legacy_parameter_change";
      break;
    }
  }

  if (status != "inner_solver_failure" &&
      status != "finite_difference_inner_failure") {
    moments = g_fun(theta);
    lambda_solver(moments, nu, opt, workspace);
    ++inner_calls;
    if (!workspace.converged) {
      ++inner_failures;
      failed_inner_status = workspace.stop_reason;
      converged = false;
      status = "final_inner_solver_failure";
    }
  }

  Rcpp::List diagnostics;
  diagnostics["status"] = status;
  diagnostics["converged"] = converged;
  diagnostics["compatibility_backend"] = true;
  diagnostics["full_stationarity_assessed"] = false;
  diagnostics["inner_calls"] = static_cast<int>(inner_calls);
  diagnostics["inner_failures"] = static_cast<int>(inner_failures);
  diagnostics["failed_inner_status"] = failed_inner_status;
  diagnostics["final_inner_status"] = workspace.stop_reason;
  diagnostics["final_inner_route_stage"] = workspace.route_stage;
  diagnostics["final_inner_route_attempts"] =
    static_cast<int>(workspace.route_attempts);
  diagnostics["final_inner_fallback_used"] = workspace.fallback_used;
  diagnostics["final_inner_unbounded"] =
    workspace.unbounded_direction_detected;

  arma::vec completed_objectives;
  if (completed > 0) {
    completed_objectives = objective_path.head(completed);
  }

  return Rcpp::List::create(
    _["theta"] = theta,
    _["theta_iter"] = theta_path.cols(0, completed),
    _["val_iter"] = completed_objectives,
    _["lambda"] = workspace.lam,
    _["method"] = "OPTIM",
    _["niter"] = static_cast<int>(completed),
    _["niters"] = static_cast<int>(completed),
    _["status"] = status,
    _["converged"] = converged,
    _["diagnostics"] = diagnostics
  );
}
