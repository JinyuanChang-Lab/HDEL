#pragma once
#include <RcppArmadillo.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

inline double scad_penalty(double beta, double lambda, double a = 3.7) {
  double abs_beta = std::abs(beta);

  if (abs_beta <= lambda) {
    return lambda * abs_beta;
  } else if (abs_beta <= a * lambda) {
    return (2.0 * a * lambda * abs_beta - abs_beta * abs_beta - lambda * lambda)
      / (2.0 * (a - 1.0));
  } else {
    return lambda * lambda * (a + 1.0) / 2.0;
  }
}

inline double scad_grad(double beta, double lambda, double a = 3.7) {
  double abs_beta = std::abs(beta);
  double sign_beta = (beta > 0) - (beta < 0);

  if (abs_beta <= lambda) {
    return lambda * sign_beta;
  } else if (abs_beta <= a * lambda) {
    double grad_val = std::max(a * lambda - abs_beta, 0.0) / (a - 1.0);
    return grad_val * sign_beta;
  } else {
    return 0.0;
  }
}

// Find the global scalar SCAD prox by comparing stationary points and segment boundaries.
inline double scad_prox_scalar(double z,
                               double lambda,
                               double scale,
                               double a = 3.7,
                               double bound = std::numeric_limits<double>::infinity()) {
  if (!(scale > 0.0) || !(lambda > 0.0)) return std::max(-bound, std::min(bound, z));
  if (!(a > 2.0)) return std::numeric_limits<double>::quiet_NaN();

  const double sign_z = (z > 0.0) - (z < 0.0);
  const double abs_z = std::abs(z);
  std::vector<double> candidates{0.0, abs_z, lambda, a * lambda};

  const double first = abs_z - scale * lambda;
  if (first > 0.0 && first <= lambda) candidates.push_back(first);

  const double denominator = a - 1.0 - scale;
  if (std::abs(denominator) > 1e-12) {
    const double middle = ((a - 1.0) * abs_z - scale * a * lambda) /
      denominator;
    if (middle >= lambda && middle <= a * lambda) {
      candidates.push_back(middle);
    }
  }

  double best = 0.0;
  double best_value = std::numeric_limits<double>::infinity();
  for (double candidate : candidates) {
    candidate = std::min(bound, std::max(candidate, 0.0));
    const double difference = candidate - abs_z;
    const double value = 0.5 * difference * difference +
      scale * scad_penalty(candidate, lambda, a);
    if (value < best_value) {
      best_value = value;
      best = candidate;
    }
  }
  return sign_z * best;
}

inline arma::vec scad_prox(const arma::vec& z,
                           double lambda,
                           double scale,
                           double a = 3.7) {
  arma::vec out(z.n_elem);
  for (arma::uword j = 0; j < z.n_elem; ++j) {
    out(j) = scad_prox_scalar(z(j), lambda, scale, a);
  }
  return out;
}
