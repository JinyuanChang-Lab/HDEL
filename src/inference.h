#pragma once

#include <RcppArmadillo.h>

#include "l1IPM.h"

// Projected normal intervals for zero-based target indices.
Rcpp::List CIs_PPEL(const arma::vec&  theta_hat,
                    MomentFun         g_fun,
                    const arma::uvec& index,
                    arma::vec         xi,
                    arma::uvec        correct_idx,
                    const double&     zeta,
                    const double&     quantile,
                    const SolverOpts& opt,
                    SEXP              ecos_control,
                    LambdaSolver      lambda_solver,
                    bool              verbose = false);
