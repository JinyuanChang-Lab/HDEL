#pragma once
#include <RcppArmadillo.h>
#include <R_ext/Rdynload.h>


Rcpp::List solve_one_qp_using_ecos(
    const arma::sp_mat& Gmat,
    const arma::sp_mat& Amat,
    const arma::vec& cvec,
    const arma::vec& hvec,
    const arma::vec& bvec,
    Rcpp::IntegerVector l,
    Rcpp::IntegerVector q,
    int e
);


struct EcosStaticProblem {
  int p;
  int r;
  int nC;   // 2r
  int mG;   // 3r + 2p
  int mA;   // 0

  // CSC of G
  Rcpp::IntegerVector Gp;
  Rcpp::IntegerVector Gi;
  Rcpp::NumericVector Gx;

  // CSC of A (empty)
  Rcpp::IntegerVector Ap;
  Rcpp::IntegerVector Ai;
  Rcpp::NumericVector Ax;

  Rcpp::IntegerVector MNP;
  Rcpp::IntegerVector l_vec;
  Rcpp::IntegerVector q_vec;
  Rcpp::IntegerVector e_val;

  Rcpp::NumericVector c_vec;
  Rcpp::NumericVector b_vec;

  Rcpp::IntegerVector bool_vars;
  Rcpp::IntegerVector int_vars;
  SEXP               control;

  static EcosStaticProblem prepare(const arma::mat& grad_mat, SEXP ecos_control);

  // Reuse the conic problem for each inference direction.
  arma::vec solve_with_rhs(const arma::vec& xi_k, double zeta) const;
};
