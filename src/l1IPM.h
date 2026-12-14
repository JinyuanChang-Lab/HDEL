#pragma once
#include "pcg_solver.h"
#include "utils.h"
#include <functional>

using MomentFun = std::function<arma::mat(const arma::vec& beta)>;

using LambdaSolver = std::function<void (const arma::mat&,
                                         double,
                                         const SolverOpts&,
                                         SolverWorkspace&)>;

template <typename WS, typename ImplFn>
inline LambdaSolver wrap_solver(ImplFn impl)
{
  return [impl](const arma::mat&   G,
                double             nu,
                const SolverOpts&        opt,
                SolverWorkspace&   ws_base)
  {
    auto* real = dynamic_cast<WS*>(&ws_base);
    if (!real)
      Rcpp::stop("wrap_solver: workspace type mismatch.");
    impl(G, nu, opt, *real);
  };
}



void optimal_lambda(const arma::mat& Gee,
                    double nu,
                    const SolverOpts& opt,
                    IPMWorkspace& wk);

// Requires validated inputs. Workers use finite, positive penalty weights;
// exceptions are retried on the caller.
void optimal_lambda_prevalidated(const arma::mat& Gee,
                                 double nu,
                                 const SolverOpts& opt,
                                 IPMWorkspace& wk,
                                 bool require_all_penalized);
