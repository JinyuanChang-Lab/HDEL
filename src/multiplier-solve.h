#pragma once

#include "l1IPM.h"

namespace hdel_multiplier {

// Generate a candidate independently for unit-weight L1 with nu > 0.
arma::vec working_set_candidate(const arma::mat& G, double nu, double gap_hint);

// Checks the logstar subproblem, not the true-log HMAMIS certificate.
bool accept_logstar_candidate(const arma::mat& G, double nu,
                              const SolverOpts& opt, const arma::vec& candidate,
                              IPMWorkspace& workspace);

enum class Input { validate, worker_checked_positive_l1 };
struct CandidateCounts {
  std::size_t attempted{0}, accepted{0};
};

inline bool eligible_logstar_candidate(const arma::mat& G, double nu,
                                       const IPMWorkspace& workspace) {
  constexpr double magnitude_limit = 1e50;
  return G.n_rows >= 2 && G.n_cols && std::isfinite(nu) &&
      nu >= 1.0 / magnitude_limit && nu <= magnitude_limit &&
      G.n_rows == workspace.n && G.n_cols == workspace.r &&
      !workspace.warm_start_available && G.is_finite() &&
      workspace.get_penalty_mask().n_elem == G.n_cols &&
      arma::all(workspace.get_penalty_mask() == 1.0) &&
      arma::abs(G).max() <= magnitude_limit;
}

// Keep caller and worker validation separate; workers cannot call R.
inline void solve(const arma::mat& G, double nu, const SolverOpts& opt,
                  IPMWorkspace& workspace, Input input = Input::validate,
                  CandidateCounts* trial = nullptr) {
  if (input == Input::worker_checked_positive_l1) {
    optimal_lambda_prevalidated(G, nu, opt, workspace, true);
    return;
  }
  if (trial && eligible_logstar_candidate(G, nu, workspace)) {
    ++trial->attempted;
    arma::vec candidate = working_set_candidate(G, nu, opt.target_gap * G.n_rows);
    if (accept_logstar_candidate(G, nu, opt, candidate, workspace)) {
      ++trial->accepted;
      return;
    }
  }
  optimal_lambda(G, nu, opt, workspace);
}

inline LambdaSolver full_solver() {
  return wrap_solver<IPMWorkspace>(
    [](const arma::mat& G, double nu, const SolverOpts& opt, IPMWorkspace& workspace) {
      solve(G, nu, opt, workspace);
    });
}

}  // namespace hdel_multiplier
