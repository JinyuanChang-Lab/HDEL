#pragma once
#include "l1IPM.h"
#include <functional>

using LogPriorFun = std::function<double (const arma::vec&)>;

inline LogPriorFun make_log_prior(const Rcpp::RObject& prior)
{
  if (prior.isS4() && Rcpp::as<std::string>(prior.attr("class")) == "Prior") {
    const std::string family = Rcpp::as<std::string>(prior.slot("family"));
    const std::size_t dimension = Rcpp::as<int>(prior.slot("dimension"));

    if (family == "gaussian") {
      arma::vec mu    = Rcpp::as<arma::vec>(prior.slot("mu"));
      arma::mat Sigma = Rcpp::as<arma::mat>(prior.slot("Sigma"));
      arma::mat invS  = arma::inv_sympd(Sigma);

      return [mu, invS](const arma::vec& x) -> double {
        if (x.n_elem != mu.n_elem)
          Rcpp::stop("Dimension mismatch: length(theta) != prior dimension");
        arma::vec d = x - mu;
        return -0.5 * arma::as_scalar(d.t() * invS * d);
      };
    }

    if (family == "custom") {
      Rcpp::Function density(prior.slot("density"));
      const bool log_scale = Rcpp::as<bool>(prior.slot("log_scale"));

      return [density, log_scale, dimension](const arma::vec& x) -> double {
        if (x.n_elem != dimension)
          Rcpp::stop("Dimension mismatch: length(theta) != prior dimension");
        const double value = Rcpp::as<double>(density(Rcpp::wrap(x)));
        if (Rcpp::NumericVector::is_na(value) || std::isnan(value))
          Rcpp::stop("Prior density returned NA or NaN");
        if (log_scale) {
          if (value == R_NegInf) return R_NegInf;
          if (!std::isfinite(value))
            Rcpp::stop("Prior log-density must be finite or -Inf");
          return value;
        }
        if (!std::isfinite(value) || value < 0.0)
          Rcpp::stop("Prior density must be finite and non-negative");
        return value == 0.0 ? R_NegInf : std::log(value);
      };
    }
  }

  if (prior.isNULL())
    return [](const arma::vec&){ return 0.0; };

  Rcpp::stop("Unknown prior specification");
}

inline bool in_domain(const arma::vec& beta, const SolverOpts& opt)
{
  if (!beta.is_finite()) return false;
  const auto& bounds = opt.sampling_bounds;
  if (bounds.n_rows) {
    for (arma::uword i = 0; i < beta.n_elem; ++i) {
      const arma::uword row = bounds.n_rows == 1 ? 0 : i;
      if (beta[i] < bounds(row, 0) || beta[i] > bounds(row, 1)) return false;
    }
    return true;
  }
  if (!std::isfinite(opt.beta_bound)) return true;
  double val = 0.0;

  if (opt.beta_norm == "inf") {
    val = arma::abs(beta).max();
  } else if (opt.beta_norm == "l1") {
    val = arma::accu(arma::abs(beta));
  } else if (opt.beta_norm == "l2") {
    val = arma::norm(beta, 2);
  } else {
    Rcpp::stop("Unknown beta_norm: %s", opt.beta_norm);
  }

  return val <= opt.beta_bound;
}

Rcpp::List MAMIS_sampler(const arma::vec& beta0,
                         MomentFun   g_fun,
                         double           nu,
                         const SolverOpts& opt,
                         Rcpp::RObject    prior_conf,
                         bool verbose,
                         bool certified_multiplier);

Rcpp::List MH_sampler(const arma::vec& beta0,
                      MomentFun   g_fun,
                      double           nu,
                      const SolverOpts& opt,
                      LambdaSolver     lambda_solver,
                      Rcpp::RObject    prior_conf,
                      bool verbose);
