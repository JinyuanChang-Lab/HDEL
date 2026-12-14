#pragma once
#include "config.h"
#include "workspace.h"
#include <functional>



// Apply the two-by-two block Jacobi preconditioner elementwise.
struct JacobiPrecond {
    arma::vec p1, p2, p3;

    inline arma::vec operator()(const arma::vec& v) const noexcept {
        const std::size_t r = v.n_elem / 2;
        arma::vec out(v.n_elem);
        out.head(r) =  p1 % v.head(r) - p2 % v.tail(r);
        out.tail(r) = -p2 % v.head(r) + p3 % v.tail(r);
        return out;
    }
};

// Solve A x = b with matrix action Hv and preconditioner M.
void pcg_solve(const arma::vec&   b,
               const std::function<arma::vec(const arma::vec&)>& Hv,
               const std::function<arma::vec(const arma::vec&)>& M,
               const double& tol,
               const SolverOpts& opt,
               PCGState& ws);
