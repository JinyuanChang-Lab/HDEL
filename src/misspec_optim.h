#pragma once

#include <RcppArmadillo.h>

#include "l1IPM.h"
#include "config.h"

Rcpp::List MisspecOptimizer(const arma::vec& beta0,
                            const arma::uvec& correct_index,
                            MomentFun        g_fun,
                            double           nu,
                            double           tau,
                            const SolverOpts& opt,
                            LambdaSolver     lambda_solver,
                            bool             verbose);
