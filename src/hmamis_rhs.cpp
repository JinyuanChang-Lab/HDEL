#include <Rcpp.h>
#include <algorithm>
#include "parallel_fenv.h"
#include <cmath>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

const double log_two = std::log(2.0);
const double log_pi = std::log(std::acos(-1.0));

// Positive nodes and weights for the 8- and 16-point Gauss-Legendre rules.
const double nodes8[] = {0.1834346424956498, 0.5255324099163290,
                         0.7966664774136267, 0.9602898564975363};
const double weights8[] = {0.3626837833783620, 0.3137066458778873,
                           0.2223810344533745, 0.1012285362903763};
const double nodes16[] = {0.09501250983763744, 0.2816035507792589,
                          0.4580167776572274, 0.6178762444026438,
                          0.7554044083550030, 0.8656312023878318,
                          0.9445750230732326, 0.9894009349916499};
const double weights16[] = {0.1894506104550685, 0.1826034150449236,
                            0.1691565193950025, 0.1495959888165767,
                            0.1246289712555339, 0.0951585116824928,
                            0.0622535239386479, 0.0271524594117541};

struct RhsIntegrand {
  const double log_tau;
  const double log_slab;
  const double log_x_over_tau;
  const double log_scale;
  const double information;

  std::pair<double, double> operator()(double t) const {
    const double a = -log_slab;
    const double b = -log_tau - t;
    const double log_inverse_sd = std::max(a, b) +
      0.5 * std::log1p(std::exp(-2.0 * std::abs(a - b)));
    const double log_cosh = std::abs(t) +
      std::log1p(std::exp(-2.0 * std::abs(t))) - log_two;
    const double log_scaled_x = log_x_over_tau - t;
    const double density = std::exp(log_inverse_sd - log_cosh - log_scale -
                                    0.5 * std::exp(2.0 * log_scaled_x));
    const double activity = information > 0.0 ?
      density / (1.0 + std::exp(2.0 * log_inverse_sd) / information) : 0.0;
    return {density, activity};
  }
};

template <std::size_t N>
std::pair<double, double> panel(const RhsIntegrand& integrand,
                               double left, double right,
                               const double (&nodes)[N], const double (&weights)[N]) {
  const double midpoint = (left + right) / 2.0;
  const double halfwidth = (right - left) / 2.0;
  double value = 0.0;
  double activity = 0.0;
  for (std::size_t i = 0; i < N; ++i) {
    const double offset = nodes[i] * halfwidth;
    const auto lower = integrand(midpoint - offset);
    const auto upper = integrand(midpoint + offset);
    value += weights[i] * (lower.first + upper.first);
    activity += weights[i] * (lower.second + upper.second);
  }
  return {halfwidth * value, halfwidth * activity};
}

bool log_rhs_density(double x, double log_tau, double log_slab,
                     double slab, double bound, double log_normalizer,
                     double information, double missing_activity,
                     std::pair<double, double>& result) {
  const double abs_x = std::abs(x);
  if (!(abs_x < bound)) {
    result = {-std::numeric_limits<double>::infinity(), missing_activity};
    return true;
  }
  if (abs_x == 0.0) {
    result = {std::numeric_limits<double>::infinity(), 0.0};
    return true;
  }
  const double a = std::log(abs_x) - log_tau;
  const double log_scale = std::max(-log_slab, -log_tau);
  const RhsIntegrand integrand{log_tau, log_slab, a, log_scale, information};
  // Integrate over the log local scale. The omitted left tail has a
  // Gaussian factor below exp(-1490). The right endpoint is at least 34
  // log units beyond the Cauchy, slab-transition and data scales.
  const double left = a - 4.0;
  const double right = std::max({0.0, log_slab - log_tau, a}) + 34.0;
  for (double width : {2.0, 1.0, 0.5, 0.25}) {
    const int count = static_cast<int>(std::ceil((right - left) / width));
    const double step = (right - left) / count;
    double high = 0.0;
    double activity = 0.0;
    double difference = 0.0;
    for (int j = 0; j < count; ++j) {
      const double begin = left + j * step;
      const double end = left + (j + 1) * step;
      const auto fine = panel(integrand, begin, end, nodes16, weights16);
      const auto coarse = panel(integrand, begin, end, nodes8, weights8);
      high += fine.first;
      activity += fine.second;
      difference += std::abs(fine.first - coarse.first) +
        std::abs(fine.second - coarse.second);
    }
    if (std::isfinite(high) && high > 0.0 && difference <= 2e-9 * high) {
      const double scaled = abs_x / slab;
      result = {std::log(high) + log_scale - log_pi -
        0.5 * (log_two + log_pi + scaled * scaled) - log_normalizer,
        std::min(1.0, activity / high)};
      return true;
    }
  }
  return false;
}

void check_rhs_evaluation(int error) {
  if (error == 1) Rcpp::stop("Non-finite HMAMIS density argument.");
  if (error == 2) Rcpp::stop("HMAMIS RHS density quadrature did not agree across rules.");
}

}  // namespace

// [[Rcpp::export(rng = false)]]
Rcpp::NumericVector hmamis_rhs_log_density_cpp(Rcpp::NumericVector x,
                                               double tau, double slab,
                                               double bound,
                                               double log_normalizer,
                                               double information = 0.0,
                                               int workers = 1) {
  if (!std::isfinite(tau) || tau <= 0.0 || !std::isfinite(slab) || slab <= 0.0 ||
      !std::isfinite(bound) || bound <= 0.0 || !std::isfinite(log_normalizer) ||
      !std::isfinite(information) || information < 0.0 ||
      workers < 1) {
    Rcpp::stop("Invalid HMAMIS RHS density configuration.");
  }
  const double log_tau = std::log(tau);
  const double log_slab = std::log(slab);
  const R_xlen_t size = x.size(), block = 4096;
  Rcpp::NumericVector out(size);
  Rcpp::NumericVector activity(information > 0.0 ? size : 0);
  // Materialize ALTREP on the caller; workers do not use the R API.
  const double *input = REAL(x);
  double *density = REAL(out), *scores = information > 0.0 ? REAL(activity) : nullptr;
  const double missing_activity = NA_REAL;
  auto evaluate = [&](R_xlen_t i) -> int {
    if (!std::isfinite(input[i])) return 1;
    std::pair<double, double> value;
    if (!log_rhs_density(input[i], log_tau, log_slab, slab, bound,
                         log_normalizer, information, missing_activity, value)) return 2;
    density[i] = value.first;
    if (scores != nullptr) scores[i] = value.second;
    return 0;
  };
  int used = 1;
  R_xlen_t limit = 1;
#ifdef _OPENMP
  HDELWorkerFloatingEnvironment caller_environment;
  if (!omp_in_parallel() && workers > 1 && caller_environment.capture()) {
    limit = std::min<R_xlen_t>(workers, std::min(omp_get_thread_limit(), omp_get_num_procs()));
    limit = std::min<R_xlen_t>(limit, size);
  }
#endif
  if (limit < 2) {
    for (R_xlen_t i = 0; i < size; ++i) {
      if (i % block == 0) Rcpp::checkUserInterrupt();
      check_rhs_evaluation(evaluate(i));
    }
  }
#ifdef _OPENMP
  else {
    std::vector<int> errors(block, 0);
    for (R_xlen_t i = 0; i < size; i += block) {
      Rcpp::checkUserInterrupt();
      const int n = static_cast<int>(std::min<R_xlen_t>(size - i, block));
      const int slots = std::min<int>(static_cast<int>(limit), n);
      int working = 0;
#pragma omp parallel num_threads(slots) reduction(+:working)
      {
        HDELWorkerFloatingEnvironment worker_environment;
        const bool have_environment = worker_environment.capture();
        const bool matching = have_environment && caller_environment.install();
        bool did_work = false;
#pragma omp for schedule(static)
        for (int j = 0; j < n; ++j) {
          errors[j] = matching ? evaluate(i + j) : 3;
          did_work = did_work || matching;
        }
        if (did_work) ++working;
        if (have_environment) worker_environment.install();
      }
      used = std::max(used, working);
      // Report the same first failing input as the original traversal.
      for (int j = 0; j < n; ++j) {
        check_rhs_evaluation(errors[j] == 3 ? evaluate(i + j) : errors[j]);
      }
    }
  }
#endif
  if (information > 0.0) out.attr("activity") = activity;
  if (workers > 1) out.attr("rhs_workers_used") = used;
  return out;
}
