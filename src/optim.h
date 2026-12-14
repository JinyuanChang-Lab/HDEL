#pragma once
#include "l1IPM.h"

Rcpp::List Optimizer(const arma::vec& beta0,
                        MomentFun   g_fun,
                        double           nu,
                        double           tau,  // SCAD parameter
                        const SolverOpts& opt,
                        LambdaSolver     lambda_solver,
                        bool verbose,
                        bool exact_start);
