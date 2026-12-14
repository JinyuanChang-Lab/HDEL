#pragma once
#include <RcppArmadillo.h>

inline arma::mat safe_inverse(const arma::mat& A, bool verbose = false) {
  arma::mat Ainv;

  arma::mat L;
  bool is_spd = arma::chol(L, A);

  if (is_spd) {
    Ainv = arma::inv_sympd(A);
    if (verbose) Rcpp::Rcout << "[safe_inverse] Used inv_sympd (SPD detected)\n";
  } else {
    Ainv = arma::pinv(A);
    if (verbose) Rcpp::Rcout << "[safe_inverse] Used pinv (not SPD)\n";
  }

  return Ainv;
}

inline arma::vec logstar(const arma::vec& x, double thresh) {
  arma::vec out(x.n_elem, arma::fill::none);
  arma::uvec idxSmall = arma::find(x <  thresh);
  arma::uvec idxLarge = arma::find(x >= thresh);
  out.elem(idxLarge) = arma::log(x.elem(idxLarge));
  arma::vec y = x.elem(idxSmall) / thresh;
  out.elem(idxSmall) = std::log(thresh) - 1.5 + 2.0*y - 0.5*arma::square(y);
  return out;
}

inline arma::vec dlogstar(const arma::vec& x, double thresh) {
  arma::vec out(x.n_elem);
  arma::uvec idxSmall = arma::find(x <  thresh);
  arma::uvec idxLarge = arma::find(x >= thresh);
  out.elem(idxLarge) = 1.0 / x.elem(idxLarge);
  arma::vec y = x.elem(idxSmall) / (thresh * thresh);
  out.elem(idxSmall) = 2.0 / thresh - y;
  return out;
}

inline arma::vec d2logstar(const arma::vec& x, double thresh) {
    arma::vec out = -1.0 / arma::square(x);
    out.elem(arma::find(x < thresh)).fill(-1.0 / (thresh * thresh));
    return out;
}

inline double U_beta(const arma::vec& lambda,
              const arma::mat& G,
              double nu,
              double thr)
{
  arma::vec g = G * lambda + 1.0;

  return arma::sum(logstar(g, thr))
    - static_cast<double>(g.n_rows) * nu * arma::norm(lambda,1);
}

inline double U_prior(const arma::vec& x,
               const arma::vec& mu,
               double sigma2)
{
  return arma::accu(arma::square(x - mu))/(2.0*sigma2);
}

inline double log_dmt(const arma::vec& x,
                       const arma::vec& mean,
                       const arma::mat& Sigma,
                       double df)
{
  const double p = static_cast<double>(x.n_elem);
  const double log_pi = std::log(M_PI);
  arma::mat invS;
  double log_det_S, sign;
  arma::log_det(log_det_S, sign, Sigma);  // log|Sigma|
  invS = safe_inverse(Sigma);

  arma::vec diff = x - mean;
  double quad_form = arma::as_scalar(diff.t() * invS * diff);  // (x - μ)^T Σ^{-1} (x - μ)

  double log_pdf = std::lgamma((p + df) / 2.0)
    - std::lgamma(df / 2.0)
    - 0.5 * p * (std::log(df) + log_pi)
    - 0.5 * log_det_S
    - ((p + df) / 2.0) * std::log1p(quad_form / df);

    return log_pdf;
}

inline double
  log_phi_one(const arma::vec& beta,
              const arma::vec& mu,
              const arma::mat& invS,
              double           const_C,
              double           half_nu_plus_p,
              double           df)
  {
    arma::vec d = beta - mu;
    double qf   = arma::as_scalar(d.t() * invS * d);   // O(p²)
    return const_C - half_nu_plus_p * std::log1p(qf / df);
  }

inline arma::vec
log_dmt_mat(const arma::mat& X,          // One p-vector per column.
            const arma::vec& mu,         // p × 1
            const arma::mat& Sigma,      // p × p  (PD)
            double           df)
{
  const double p      = static_cast<double>(X.n_rows);
  const double log_pi = std::log(M_PI);

  // Reuse the inverse scale and log determinant across draws.
  double log_det_S , sign;
  arma::mat invS;
  arma::log_det(log_det_S, sign, Sigma);
  if (sign <= 0)
    Rcpp::stop("Sigma must be positive-definite");
  invS = safe_inverse(Sigma);

  arma::mat centered =X.each_col() - mu;             // p × n
  arma::vec quad  = arma::sum( (invS * centered) % centered , 0 ).t();

  arma::vec log_pdf = std::lgamma((p+df)/2.0) - std::lgamma(df/2.0)
    - 0.5 * p * (std::log(df) + log_pi)
    - 0.5 * log_det_S
    - 0.5 * (p+df) * arma::log1p( quad / df );

    return log_pdf;                              // n × 1
}

inline arma::vec
dmt_mat(const arma::mat& X,
        const arma::vec& mu,
        const arma::mat& Sigma,
        double           df)
{
  return arma::exp( log_dmt_mat(X, mu, Sigma, df) );
}

inline void apply_xi_adjustment(arma::mat& mat,
                         const arma::vec& xi,
                         const arma::uvec& mis_idx)
{
  if (xi.n_elem == 0 || mis_idx.n_elem == 0) return;
  if (xi.n_elem != mis_idx.n_elem) {
    Rcpp::stop("Length of xi does not match number of misspecified indices.");
  }
  for (arma::uword k = 0; k < mis_idx.n_elem; ++k) {
    arma::uword col = mis_idx[k];
    if (col >= mat.n_cols) {
      Rcpp::stop("Misspecified index out of bounds when adjusting xi.");
    }
    mat.col(col) -= xi[k];
  }
}

