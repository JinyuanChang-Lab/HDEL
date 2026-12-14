#include "multiplier-solve.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace {

using Wide = long double;

const Wide wide_epsilon = std::numeric_limits<Wide>::epsilon();
const Wide wide_infinity = std::numeric_limits<Wide>::infinity();

// Independent, conservative floating-point checks on the supplied moment
// matrix. These are not an arbitrary-precision interval certificate.
Wide rounding_margin(Wide magnitude, std::size_t terms) {
  const Wide operations = static_cast<Wide>(terms) + 1.0L;
  const Wide factor = 16.0L * wide_epsilon * operations;
  if (!std::isfinite(magnitude) || !(factor < 0.01L)) return wide_infinity;
  return factor * magnitude +
    16.0L * operations * std::numeric_limits<Wide>::min();
}

Wide log_approximation(Wide positive, Wide& error) {
  int exponent = 0;
  Wide mantissa = std::frexp(positive, &exponent);
  if (mantissa < 0.75L) {
    mantissa *= 2.0L;
    --exponent;
  }
  const Wide ratio = (mantissa - 1.0L) / (mantissa + 1.0L);
  const Wide square = ratio * ratio;
  Wide polynomial = 0.0L;
  for (int k = 23; k >= 0; --k) {
    polynomial = 1.0L / (2 * k + 1) + square * polynomial;
  }
  const Wide log_two = 0.693147180559945309417232121458176568L;
  const Wide result = 2.0L * ratio * polynomial + exponent * log_two;
  // |ratio| <= 1/5 bounds the 24-term log-series tail by 1e-32.
  error = 1e-32L + rounding_margin(1.0L + std::abs(exponent * log_two), 64);
  return result;
}

Wide maximum_score(const arma::mat& G, const std::vector<Wide>& dual) {
  Wide max_score = 0.0L;
  for (arma::uword j = 0; j < G.n_cols; ++j) {
    const double* column = G.colptr(j);
    Wide score = 0.0L, magnitude = 0.0L;
    for (arma::uword i = 0; i < G.n_rows; ++i) {
      const Wide term = static_cast<Wide>(column[i]) * dual[i];
      score += term;
      magnitude += std::abs(term);
    }
    const Wide upper = std::abs(score) + rounding_margin(magnitude, G.n_rows);
    if (!std::isfinite(upper)) return wide_infinity;
    max_score = std::max(max_score, upper);
  }
  return max_score;
}

struct ProfileBounds {
  double lower{0.0};
  double upper{std::numeric_limits<double>::infinity()};
  arma::vec lambda;
};

double outward_double(Wide value, bool upward) {
  double out = static_cast<double>(value);
  if (std::isfinite(out) &&
      (upward ? static_cast<Wide>(out) < value : static_cast<Wide>(out) > value)) {
    out = std::nextafter(out, upward ?
      std::numeric_limits<double>::infinity() :
      -std::numeric_limits<double>::infinity());
  }
  return out;
}

void try_bounds(const arma::mat& G, const arma::vec& lambda, Wide penalty,
                ProfileBounds& best) {
  if (!lambda.is_finite()) return;
  std::vector<Wide> z(G.n_rows, 1.0L), magnitude(G.n_rows, 1.0L);
  Wide norm1 = 0.0L;
  for (arma::uword j = 0; j < G.n_cols; ++j) {
    if (lambda[j] == 0.0) continue;
    norm1 += std::abs(lambda[j]);
    const double* column = G.colptr(j);
    for (arma::uword i = 0; i < G.n_rows; ++i) {
      const Wide term = static_cast<Wide>(column[i]) * lambda[j];
      z[i] += term;
      magnitude[i] += std::abs(term);
    }
  }

  std::vector<Wide> dual(G.n_rows);
  Wide primal = 0.0L, primal_magnitude = 0.0L, dual_sum = 0.0L;
  for (arma::uword i = 0; i < G.n_rows; ++i) {
    const Wide lower_z = z[i] - rounding_margin(magnitude[i], G.n_cols);
    if (!(lower_z > 0.0L) || !std::isfinite(lower_z)) return;
    Wide error;
    const Wide log_z = log_approximation(lower_z, error);
    const Wide log_lower_z = log_z - error;
    primal += log_lower_z;
    primal_magnitude += std::abs(log_lower_z);
    dual[i] = 1.0L / z[i];
    dual_sum += dual[i];
  }
  if (!(dual_sum > 0.0L) || !std::isfinite(dual_sum)) return;

  const Wide penalty_margin = rounding_margin(penalty, 2);
  const Wide cost = (penalty + penalty_margin) *
    (norm1 + rounding_margin(norm1, G.n_cols));
  const Wide value = primal - cost -
    rounding_margin(primal_magnitude + cost, G.n_rows);
  const double lower = outward_double(std::max(0.0L, value), false);

  // log(z) <= u*z - 1 - log(u) for u > 0. After scaling a candidate
  // u, check every dual constraint again before using its upper bound.
  const Wide max_score = maximum_score(G, dual);
  const Wide penalty_lower = penalty - penalty_margin;
  if (!(penalty_lower > 0.0L) || !std::isfinite(max_score)) return;
  const Wide limit = max_score > 0.0L ? penalty_lower / max_score : wide_infinity;
  const Wide scale = std::min(static_cast<Wide>(G.n_rows) / dual_sum, limit) *
    (1.0L - rounding_margin(1.0L, 128));
  if (!(scale > 0.0L) || !std::isfinite(scale)) return;
  for (Wide& u : dual) {
    u *= scale;
    if (!(u > 0.0L) || !std::isfinite(u)) return;
  }
  if (maximum_score(G, dual) > penalty_lower) return;
  Wide dual_value = 0.0L, dual_magnitude = 0.0L;
  for (Wide u : dual) {
    Wide error;
    const Wide log_u = log_approximation(u, error);
    const Wide term = u - 1.0L - log_u + error +
      rounding_margin(u + 1.0L + std::abs(log_u), 4);
    dual_value += term;
    dual_magnitude += std::abs(term);
  }
  const double upper = outward_double(
    dual_value + rounding_margin(dual_magnitude, G.n_rows), true
  );
  if (!std::isfinite(lower) || !std::isfinite(upper) || upper < lower) return;

  // Primal and dual witnesses need not come from the same feasible iterate.
  const double improved_lower = std::max(best.lower, lower);
  const double improved_upper = std::min(best.upper, upper);
  if (improved_upper < improved_lower) return;
  if (improved_lower > best.lower) best.lambda = lambda;
  best.lower = improved_lower;
  best.upper = improved_upper;
}

double profile_gap(const ProfileBounds& b) {
  const double gap = outward_double(static_cast<Wide>(b.upper) - b.lower, true);
  return gap > 0.0 ? std::nextafter(gap, std::numeric_limits<double>::infinity()) : gap;
}

bool meets_gap(const ProfileBounds& b, double tolerance) {
  const double gap = profile_gap(b);
  return std::isfinite(gap) && gap >= 0.0 && gap <= tolerance;
}

arma::vec feasible_start(const arma::mat& G, arma::vec lambda) {
  if (lambda.is_finite()) {
    const arma::vec predictor = G * lambda;
    if (predictor.is_finite()) {
      const double minimum = predictor.min();
      if (minimum < -0.99) lambda *= 0.95 / -minimum;
      return lambda;
    }
  }
  return arma::vec(G.n_cols, arma::fill::zeros);
}

void refine_true_log(const arma::mat& G, Wide penalty, double tolerance,
                     std::size_t max_sweeps, arma::vec lambda,
                     ProfileBounds& best) {
  const double cost_per_coordinate = static_cast<double>(penalty);
  for (std::size_t sweep = 0; sweep < max_sweeps; ++sweep) {
    Rcpp::checkUserInterrupt();
    arma::vec z = 1.0 + G * lambda;
    if (!z.is_finite() || z.min() <= 0.0) return;
    bool moved = false;
    for (arma::uword j = 0; j < G.n_cols; ++j) {
      const arma::vec ratio = G.col(j) / z;
      const double gradient = arma::accu(ratio);
      const double curvature = arma::dot(ratio, ratio);
      if (!std::isfinite(gradient) || !std::isfinite(curvature) ||
          !(curvature > 0.0)) continue;
      const double coordinate = lambda[j];
      // Coordinate proximal Newton for the concave log term and L1 cost.
      const double forward = coordinate * curvature + gradient;
      const double next = std::copysign(
        std::max(std::abs(forward) - cost_per_coordinate, 0.0), forward
      ) / curvature;
      const double delta = next - coordinate;
      if (!std::isfinite(delta) || delta == 0.0) continue;
      double step = 1.0;
      for (std::size_t backtrack = 0; backtrack < 32; ++backtrack) {
        const double trial = step == 1.0 ? next : coordinate + step * delta;
        const double distance = trial - coordinate;
        const arma::vec change = distance * ratio;
        if (change.min() > -1.0) {
          const double cost =
            cost_per_coordinate * (std::abs(trial) - std::abs(coordinate));
          const double improvement = arma::accu(arma::log1p(change)) - cost;
          const double linear = gradient * distance - cost;
          if (std::isfinite(improvement) && improvement > 0.0 &&
              improvement >= 1e-4 * std::max(0.0, linear)) {
            z += distance * G.col(j);
            lambda[j] = trial;
            moved = true;
            break;
          }
        }
        step *= 0.5;
      }
    }
    if (sweep < 3 || (sweep + 1) % 5 == 0 || !moved || sweep + 1 == max_sweeps) {
      try_bounds(G, lambda, penalty, best);
      if (meets_gap(best, tolerance) || !moved) return;
    }
  }
}

Rcpp::List profile_result(const ProfileBounds& bounds, bool certified,
                          bool plateau, const char* status) {
  return Rcpp::List::create(
    Rcpp::Named("log_kernel") = certified ? -bounds.lower : NA_REAL,
    Rcpp::Named("lower") = bounds.lower,
    Rcpp::Named("upper") = bounds.upper,
    Rcpp::Named("gap") = profile_gap(bounds),
    Rcpp::Named("lambda") = Rcpp::NumericVector(bounds.lambda.begin(), bounds.lambda.end()),
    Rcpp::Named("certified") = certified,
    Rcpp::Named("plateau") = plateau,
    Rcpp::Named("status") = status,
    Rcpp::Named("certificate_scope") = "guarded_floating_point_full_moment_fenchel_gap"
  );
}

}  // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_profile_cpp(const arma::mat& G, double nu,
                             double gap_tolerance, Rcpp::List opt_list) {
  if (G.n_rows == 0 || G.n_cols == 0 || !G.is_finite()) {
    Rcpp::stop("HMAMIS requires a finite, nonempty moment matrix.");
  }
  if (!(nu > 0.0) || !std::isfinite(nu) ||
      !(gap_tolerance > 0.0) || !std::isfinite(gap_tolerance)) {
    Rcpp::stop("HMAMIS multiplier tuning and gap tolerance must be finite and positive.");
  }

  ProfileBounds best;
  best.lambda.zeros(G.n_cols);
  const Wide penalty = static_cast<Wide>(G.n_rows) * nu;
  if (!std::isfinite(penalty)) return profile_result(best, false, false, "penalty_overflow");
  const std::vector<Wide> ones(G.n_rows, 1.0L);
  if (maximum_score(G, ones) <= penalty - rounding_margin(penalty, 2)) {
    best.upper = 0.0;
    return profile_result(best, true, true, "zero_multiplier_plateau");
  }

  SolverOpts options;
  fill_from_list(options, opt_list);
  finalize_solver_opts(options);
  options.target_gap = std::min(options.target_gap,
    std::max(1e-12, gap_tolerance / (100.0 * G.n_rows)));
  IPMWorkspace workspace(G.n_rows, G.n_cols);
  workspace.set_warm_start(best.lambda);
  hdel_multiplier::solve(G, nu, options, workspace);
  try_bounds(G, workspace.lam, penalty, best);
  if (meets_gap(best, gap_tolerance)) {
    return profile_result(best, true, false, "ipm_candidate_gap_checked");
  }

  if (std::isfinite(static_cast<double>(penalty))) {
    const arma::vec initial = feasible_start(G, workspace.lam);
    try_bounds(G, initial, penalty, best);
    if (!meets_gap(best, gap_tolerance)) {
      refine_true_log(G, penalty, gap_tolerance,
                      std::min<std::size_t>(options.MAX_NT_ITER, 200), initial, best);
    }
  }
  if (!std::isfinite(best.upper)) {
    const arma::vec zero(G.n_cols, arma::fill::zeros);
    try_bounds(G, zero, penalty, best);
  }
  const bool passed = meets_gap(best, gap_tolerance);
  return profile_result(best, passed, false,
    passed ? "true_log_gap_checked" : "profile_gap_not_certified");
}
