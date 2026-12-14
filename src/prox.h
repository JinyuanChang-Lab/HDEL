#pragma once

#include "scad.h"

inline double l1_prox_scalar(double z, double threshold) {
  if (!(threshold > 0.0)) return z;
  const double magnitude = std::max(std::abs(z) - threshold, 0.0);
  return ((z > 0.0) - (z < 0.0)) * magnitude;
}

inline arma::vec l1_prox(const arma::vec& z, double threshold) {
  arma::vec out(z.n_elem);
  for (arma::uword j = 0; j < z.n_elem; ++j) {
    out(j) = l1_prox_scalar(z(j), threshold);
  }
  return out;
}
