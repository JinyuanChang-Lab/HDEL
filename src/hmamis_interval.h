#pragma once

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <vector>

namespace hmamis_interval {

// Enclose exact operations on binary64 inputs. Force a binary64 store before
// moving to the next representable value (including on extended evaluators).
struct Bounds {
  double lo, hi;
  bool finite() const {
    return std::isfinite(lo) && std::isfinite(hi) && lo <= hi;
  }
};

inline Bounds exact(double x) { return {x, x}; }
inline double down(double x) {
  return std::nextafter(x, -std::numeric_limits<double>::infinity());
}
inline double up(double x) {
  return std::nextafter(x, std::numeric_limits<double>::infinity());
}
inline Bounds invalid() {
  return exact(std::numeric_limits<double>::quiet_NaN());
}
inline Bounds outward(double lower, double upper) {
  volatile double lo = lower, hi = upper;
  return {down(lo), up(hi)};
}
inline Bounds add(Bounds a, Bounds b) {
  return outward(a.lo + b.lo, a.hi + b.hi);
}
inline Bounds subtract(Bounds a, Bounds b) {
  return outward(a.lo - b.hi, a.hi - b.lo);
}
inline Bounds negate(Bounds a) { return {-a.hi, -a.lo}; }
inline Bounds times(Bounds a, Bounds b) {
  const double x = a.lo * b.lo, y = a.lo * b.hi;
  const double z = a.hi * b.lo, w = a.hi * b.hi;
  return outward(std::min(std::min(x, y), std::min(z, w)),
                 std::max(std::max(x, y), std::max(z, w)));
}
inline Bounds reciprocal(Bounds a) {
  if (!(a.lo > 0) || !a.finite()) return invalid();
  return outward(1.0 / a.hi, 1.0 / a.lo);
}
inline Bounds divide(Bounds a, Bounds b) { return times(a, reciprocal(b)); }
inline double abs_upper(Bounds a) {
  return std::max(std::abs(a.lo), std::abs(a.hi));
}
inline double abs_lower(Bounds a) {
  return a.lo > 0 ? a.lo : a.hi < 0 ? -a.hi : 0;
}

inline bool usable_environment() {
#ifdef __FAST_MATH__
  return false;
#else
  volatile double normal = std::numeric_limits<double>::min();
  volatile double subnormal = normal * 0.5;
  volatile double doubled = subnormal + subnormal;
  return std::numeric_limits<double>::is_iec559 &&
    std::numeric_limits<double>::digits == 53 &&
    std::fegetround() == FE_TONEAREST &&
    subnormal > 0 && doubled == normal;
#endif
}

// An endpoint dot product sums at most 2n rounded operations. The upper
// bound on its error uses the computed absolute-products sum, inflated for
// its own rounding. 8*eps*(n+1) dominates both errors while that factor is
// below 0.01. The additional normal-minimum term covers gradual underflow.
// Nonfinite products, sums or error bounds are not certified.
template <typename Value>
Bounds dot(const double* a, std::size_t n, const Value& value) {
  double lo = 0, hi = 0, magnitude = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (a[i] == 0) continue;
    const Bounds x = value(i);
    if (!x.finite()) return invalid();
    const double l = a[i] * (a[i] > 0 ? x.lo : x.hi);
    const double h = a[i] * (a[i] > 0 ? x.hi : x.lo);
    lo += l; hi += h;
    magnitude += std::max(std::abs(l), std::abs(h));
  }
  const double work = static_cast<double>(n) + 1;
  const double factor = 8 * std::numeric_limits<double>::epsilon() * work;
  if (!(factor < 0.01) || !std::isfinite(magnitude)) return invalid();
  const double guard = up(up(factor * magnitude) +
    up(8 * work * std::numeric_limits<double>::min()));
  return outward(lo - guard, hi + guard);
}

inline Bounds log_point(double x) {
  if (!(x > 0) || !std::isfinite(x)) return invalid();
  if (x == 1) return exact(0);
  int exponent = 0;
  double m = std::frexp(x, &exponent);
  if (m < 0.75) { m *= 2; --exponent; }
  const Bounds ratio = divide(subtract(exact(m), exact(1)), add(exact(m), exact(1)));
  const Bounds square = times(ratio, ratio);
  Bounds poly = exact(0);
  for (int k = 23; k >= 0; --k) {
    poly = add(reciprocal(exact(2 * k + 1)), times(square, poly));
  }
  // |(m-1)/(m+1)| <= 1/5, so the remaining atanh series has
  // magnitude < 2*(1/5)^49 / (49*(1 - 1/25)) < 1e-34.
  const Bounds log_m = add(times(times(exact(2), ratio), poly), {-1e-34, 1e-34});
  // Consecutive binary64 numbers bracketing the exact log(2).
  const double log2_lower = 0.693147180559945286226763982995180413;
  return add(log_m, times(exact(exponent), {log2_lower, up(log2_lower)}));
}

inline Bounds log(Bounds x) {
  if (!x.finite()) return invalid();
  return {log_point(x.lo).lo, log_point(x.hi).hi};
}

inline Bounds exp_negative(double x) {
  if (x == 0) return exact(1);
  if (x >= 64) return {0, std::ldexp(1.0, -64)}; // e > 2.
  const Bounds t = outward(std::ldexp(x, -7), std::ldexp(x, -7));
  Bounds sum = exact(1);
  // exp(t) = 1 + t*(1 + t/2*(...)), 0 <= t <= 1/2.
  // 2*(1/2)^17/17! < 1e-18 bounds the omitted terms.
  for (int k = 16; k > 0; --k) {
    sum = add(exact(1), times(divide(t, exact(k)), sum));
  }
  sum = reciprocal(add(sum, {0, 1e-18}));
  for (int k = 0; k < 7; ++k) sum = times(sum, sum);
  return sum;
}

inline Bounds sigmoid_point(double x) {
  if (x == 0) return exact(0.5);
  const Bounds small = exp_negative(std::abs(x));
  const Bounds norm = add(exact(1), small);
  const Bounds result = x > 0 ? reciprocal(norm) : divide(small, norm);
  return {std::max(0.0, result.lo), std::min(1.0, result.hi)};
}

inline Bounds sigmoid(Bounds x) {
  if (!x.finite()) return invalid();
  return {sigmoid_point(x.lo).lo, sigmoid_point(x.hi).hi};
}

} // namespace hmamis_interval
