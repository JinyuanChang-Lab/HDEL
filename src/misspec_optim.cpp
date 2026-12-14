#include "misspec_optim.h"

#include <algorithm>

#include "utils.h"
#include "scad.h"
#include "profile.h"

using namespace Rcpp;

namespace {

double objective_value(const arma::mat& h_ee,
                       const arma::vec& lambda,
                       const arma::vec& xi,
                       double           nu,
                       double           tau,
                       double           n,
                       const arma::vec& penalty_mask)
{
  arma::vec lambda_g = 1.0 + h_ee * lambda;
  double part1 = arma::accu(logstar(lambda_g, 1.0 / n));
  double penalty = nu * n * arma::dot(penalty_mask, arma::abs(lambda));
  return part1 - penalty;
}

double scad_obj(const arma::vec& xi,
                double           tau,
                double           n)
{
  double scad_sum = 0.0;
  for (arma::uword i = 0; i < xi.n_elem; ++i) {
    scad_sum += scad_penalty(xi[i], tau);
  }
  return n * scad_sum;
}

struct GradOut {
  arma::vec grad;
  arma::uvec prox;
};

GradOut misspec_gradient(const arma::vec& B,
                         std::size_t       p,
                         const arma::mat&  g_base,
                         const arma::uvec& mis_idx,
                         double            base_obj,
                         IPMWorkspace&     wk,
                         double            nu,
                         double            tau,
                         double            n,
                         const arma::vec&  penalty_mask,
                         const SolverOpts& opt,
                         MomentFun         g_fun,
                         LambdaSolver      lambda_solver)
{
  const double eps = opt.finite_diff_eps > 0 ? opt.finite_diff_eps : 1e-6;
  const std::size_t r = g_base.n_cols;
  const std::size_t xi_dim = mis_idx.n_elem;
  arma::vec grad(B.n_elem, arma::fill::zeros);
  arma::uvec add_idx;

  const arma::uvec& supp_B = arma::find(B != 0);

  for (auto j : supp_B) {
    arma::vec B_eps = B;
    B_eps[j] += eps;

    arma::vec theta_eps = B_eps.head(p);
    arma::vec xi_eps = B_eps.tail(xi_dim);

    arma::mat g_eps;
    if (j < p) {
      g_eps = g_fun(theta_eps);
    } else {
      g_eps = g_base;
    }

    if (g_eps.n_cols != r) {
      Rcpp::stop("Moment function returned unexpected number of columns.");
    }
    if (g_eps.n_rows == 0) {
      Rcpp::stop("Moment function returned empty matrix.");
    }

    arma::mat h_eps = g_eps;
    apply_xi_adjustment(h_eps, xi_eps, mis_idx);


    double obj_eps = objective_value(h_eps,
                                     wk.lam,
                                     xi_eps,
                                     nu,
                                     tau,
                                     static_cast<double>(h_eps.n_rows),
                                     penalty_mask);

    grad(j) = (obj_eps - base_obj) / eps;

    if (std::abs(B(j) - opt.learning_rate * grad(j)) <= static_cast<double>(n) * tau * opt.learning_rate){
      add_idx = arma::join_cols(add_idx, arma::uvec{ j });
    }

    grad(j) += n * scad_grad(B(j), tau);

  }


  return {grad, add_idx};
}

} // namespace

Rcpp::List MisspecOptimizer(const arma::vec& beta0,
                            const arma::uvec& correct_index_in,
                            MomentFun        g_fun,
                            double           nu,
                            double           tau,
                            const SolverOpts& opt,
                            LambdaSolver      lambda_solver,
                            bool              verbose)
{
  const std::size_t p = beta0.n_elem;
  if (p == 0) {
    Rcpp::stop("MisspecOptimizer requires a non-empty initial theta.");
  }

  arma::mat g_init = g_fun(beta0);
  if (g_init.n_cols == 0 || g_init.n_rows == 0) {
    Rcpp::stop("Moment function returned an empty matrix at initialization.");
  }
  const std::size_t r = g_init.n_cols;
  const std::size_t n_rows = g_init.n_rows;
  if (r < p) {
    Rcpp::stop("Number of moments is smaller than parameter dimension.");
  }

  arma::uvec correct_idx = correct_index_in;
  if (correct_idx.n_elem == 0) {
    if (p > r) {
      Rcpp::stop("Number of parameters exceeds number of moments.");
    }
    correct_idx = arma::regspace<arma::uvec>(0, p - 1);
  } else {
    correct_idx = arma::sort(correct_idx);
    for (arma::uword i = 0; i < correct_idx.n_elem; ++i) {
      if (correct_idx[i] < 1) {
        Rcpp::stop("correct_index must be 1-based positive integers.");
      }
      correct_idx[i] -= 1;
      if (correct_idx[i] >= r) {
        Rcpp::stop("correct_index contains value exceeding number of moments.");
      }
    }
    correct_idx = arma::unique(correct_idx);
  }
  if (correct_idx.n_elem < p) {
    Rcpp::stop("correct_index must contain at least p indices.");
  }

  arma::uvec indicator(r, arma::fill::ones);
  indicator(correct_idx).zeros();
  arma::uvec mis_idx = arma::find(indicator == 1);
  const std::size_t xi_dim = mis_idx.n_elem;

  arma::vec g_means = arma::mean(g_init, 0).t();
  arma::vec xi(xi_dim, arma::fill::zeros);
  if (xi_dim > 0) {
    for (arma::uword i = 0; i < xi_dim; ++i) {
      arma::uword idx = mis_idx[i];
      xi[i] = g_means[idx];
    }
  }

  arma::vec B(p + xi_dim);
  B.head(p) = beta0;
  if (xi_dim > 0) {
    B.tail(xi_dim) = xi;
  }

  std::size_t iter_max = opt.max_iter > 0 ? opt.max_iter : 200;
  arma::mat B_iter(B.n_elem, iter_max + 1, arma::fill::zeros);
  B_iter.col(0) = B;
  arma::vec val_iter(iter_max, arma::fill::zeros);

  arma::vec m(B.n_elem, arma::fill::zeros);
  arma::vec v(B.n_elem, arma::fill::zeros);
  arma::vec m_hat(B.n_elem, arma::fill::zeros);
  arma::vec v_hat(B.n_elem, arma::fill::zeros);

  arma::vec penalty_mask(r, arma::fill::ones);
  if (!correct_idx.is_empty()) {
    penalty_mask(correct_idx).zeros();
  }

  IPMWorkspace wk(n_rows, r);
  wk.set_penalty_mask(penalty_mask);

  arma::mat g_curr = g_init;
  arma::mat h_curr = g_curr;
  apply_xi_adjustment(h_curr, xi, mis_idx);
  wk.set_penalty_mask(penalty_mask);
  lambda_solver(h_curr, nu, opt, wk);
  double obj_curr = objective_value(h_curr,
                                    wk.lam,
                                    xi,
                                    nu,
                                    tau,
                                    static_cast<double>(n_rows),
                                    penalty_mask);

  val_iter(0) = obj_curr + scad_obj(xi, tau, static_cast<double>(n_rows));

  arma::uvec support = arma::find(B != 0);
  std::size_t iter = 0;

  for (iter = 0; iter < iter_max; ++iter) {
    if (iter > 0) {
      arma::vec theta = B.head(p);
      arma::vec xi_part = B.tail(xi_dim);
      g_curr = g_fun(theta);
      if (g_curr.n_cols != r) {
        Rcpp::stop("Moment function returned unexpected number of columns.");
      }
      h_curr = g_curr;
      apply_xi_adjustment(h_curr, xi_part, mis_idx);
      wk.resize(n_rows, r);
      wk.set_penalty_mask(penalty_mask);
      lambda_solver(h_curr, nu, opt, wk);
      obj_curr = objective_value(h_curr,
                                 wk.lam,
                                 xi_part,
                                 nu,
                                 tau,
                                 static_cast<double>(n_rows),
                                 penalty_mask);
      if (iter < val_iter.n_elem) {
        val_iter(iter) = obj_curr + scad_obj(xi_part, tau, static_cast<double>(n_rows));
      }
    }
    auto driv = misspec_gradient(B,
                                 p,
                                 g_curr,
                                 mis_idx,
                                 obj_curr,
                                 wk,
                                 nu,
                                 tau,
                                 static_cast<double>(n_rows),
                                 penalty_mask,
                                 opt,
                                 g_fun,
                                 lambda_solver);

    if (!driv.prox.is_empty()) {
      B.elem(driv.prox).zeros();
    }

    support = arma::find(B != 0);

    m = opt.mom_beta1 * m + (1.0 - opt.mom_beta1) * driv.grad;
    v = opt.mom_beta2 * v + (1.0 - opt.mom_beta2) * (driv.grad % driv.grad);

    double beta1_pow = std::pow(opt.mom_beta1, iter + 1);
    double beta2_pow = std::pow(opt.mom_beta2, iter + 1);
    m_hat = m / (1.0 - beta1_pow);
    v_hat = v / (1.0 - beta2_pow);

    arma::vec step = opt.learning_rate * m_hat / (arma::sqrt(v_hat) + opt.eps_adam);

    B.elem(support) -= step.elem(support);


    if (iter + 1 < B_iter.n_cols) {
      B_iter.col(iter + 1) = B;
    }

    if (iter > 0 && iter < iter_max) {
      double diff = arma::max(arma::abs(B_iter.col(iter) - B_iter.col(iter - 1)));
      if (diff < opt.tolerance) {
        if (verbose) {
          Rcpp::Rcout << "MisspecOptimizer converged at iteration " << iter << "\n";
        }
        break;
      }
    }

    if (verbose && ((iter + 1) % 50 == 0)) {
      Rcpp::Rcout << "[MisspecOptimizer] Iter " << iter + 1
                  << ", objective = " << obj_curr << "\n";
    }
  }

  arma::vec theta_final = B.head(p);
  arma::vec xi_final = B.tail(xi_dim);
  arma::mat g_final = g_fun(theta_final);
  arma::mat h_final = g_final;
  apply_xi_adjustment(h_final, xi_final, mis_idx);
  wk.resize(n_rows, r);
  wk.set_penalty_mask(penalty_mask);
  lambda_solver(h_final, nu, opt, wk);
  double final_obj = objective_value(h_final,
                                     wk.lam,
                                     xi_final,
                                     nu,
                                     tau,
                                     static_cast<double>(n_rows),
                                     penalty_mask);

  const std::size_t completed_iterations = std::min(iter + 1, iter_max);
  arma::mat final_B_iter = B_iter.cols(0, completed_iterations);
  arma::vec final_val = val_iter.head(completed_iterations);
  if (final_val.n_elem > 0) {
    final_val[final_val.n_elem - 1] = final_obj + scad_obj(xi_final, tau, static_cast<double>(n_rows));
  }

  Rcpp::IntegerVector correct_idx_out(correct_idx.n_elem);
  for (arma::uword i = 0; i < correct_idx.n_elem; ++i) {
    correct_idx_out[i] = static_cast<int>(correct_idx[i] + 1);
  }
  Rcpp::IntegerVector mis_idx_out(mis_idx.n_elem);
  for (arma::uword i = 0; i < mis_idx.n_elem; ++i) {
    mis_idx_out[i] = static_cast<int>(mis_idx[i] + 1);
  }

  const Rcpp::List diagnostics = Rcpp::List::create(
    Rcpp::_ ["profile_contract_version"] = "1.0",
    Rcpp::_ ["profile"] = Rcpp::List::create(
      Rcpp::_ ["name"] = "legacy_misspecification_compatibility",
      Rcpp::_ ["stage"] = "single_stage",
      Rcpp::_ ["objective"] = "legacy_unverified_misspecification_objective",
      Rcpp::_ ["parameter_dimension"] = static_cast<int>(p + xi_dim),
      Rcpp::_ ["auxiliary_dimension"] = static_cast<int>(xi_dim),
      Rcpp::_ ["multiplier_weight_rule"] = "known_moment_zero_one_mask",
      Rcpp::_ ["paper_contract_verified"] = false,
      Rcpp::_ ["backend_active"] = true
    ),
    Rcpp::_ ["shared_numerical_controls"] = true,
    Rcpp::_ ["compatibility_backend"] = true
  );

  return List::create(
    _["theta"] = theta_final,
    _["xi"] = xi_final,
    _["B_iter"] = final_B_iter,
    _["val_iter"] = final_val,
    _["lambda"] = wk.lam,
    _["method"] = "MISSPEC",
    _["niter"] = completed_iterations,
    _["correct_index"] = correct_idx_out,
    _["mis_index"] = mis_idx_out,
    _["diagnostics"] = diagnostics
  );
}
