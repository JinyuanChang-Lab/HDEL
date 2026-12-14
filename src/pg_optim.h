#pragma once

#include "l1IPM.h"
#include "profile.h"

Rcpp::List ProfiledProximalGradientOptimizer(
    const arma::vec& initial_parameter,
    const ProfileAdapter& profile,
    double nu,
    const SolverOpts& opt,
    LambdaSolver lambda_solver,
    const std::string& method,
    bool verbose);

Rcpp::List ProximalGradientOptimizer(const arma::vec& beta0,
                                     MomentFun g_fun,
                                     double nu,
                                     double tau,
                                     const SolverOpts& opt,
                                     LambdaSolver lambda_solver,
                                     MultiplierPenaltyKind multiplier_penalty,
                                     double multiplier_scad_shape,
                                     bool verbose,
                                     Rcpp::RObject gradient_settings);
