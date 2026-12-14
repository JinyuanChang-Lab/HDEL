#pragma once

#include <RcppArmadillo.h>

namespace hdel_hmamis {
// Existing single-point candidate applied to the supplied moment matrix
// using the exact unit residual. No R calls or random state.
arma::vec moment_candidate(const arma::mat& G, double nu, double tolerance);
bool candidate_worker_reductions_safe();
}
