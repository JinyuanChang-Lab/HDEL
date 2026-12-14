// Use the caller's Gaussian draws in the same order as the serial product.
#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <algorithm>
#include <cmath>
#include <vector>

#if defined(_OPENMP)
#include <omp.h>
#endif
#ifndef FCONE
#define FCONE
#endif

// [[Rcpp::export(rng = false)]]
Rcpp::List overid_reference_rows_cpp(Rcpp::NumericMatrix normals,
                                    Rcpp::NumericMatrix transposed_factor,
                                    int requested) {
  auto fallback = [](const char* reason) {
    return Rcpp::List::create(Rcpp::_["reference"] = R_NilValue,
                              Rcpp::_["used_workers"] = 1,
                              Rcpp::_["reason"] = reason);
  };
#if defined(_OPENMP)
  const int m = normals.nrow(), k = normals.ncol();
  const int n = transposed_factor.ncol();
  // Cap Gaussian-product scratch at 8 MiB per thread.
  if (m < 2 || n < 2 || k < 1 || k != transposed_factor.nrow() ||
      n > 2048 || k > 2048 || requested < 2)
    return fallback("reference_workspace_or_shape");
  if (omp_in_parallel()) return fallback("nested_workers_disabled");
  const int block_size = std::min(512, std::max(32, 1024 * 1024 / n));
  const int blocks = 1 + (m - 1) / block_size;
  const int planned = std::min({requested, blocks, 4, omp_get_thread_limit(),
                                omp_get_num_procs()});
  if (planned < 2) return fallback("native_thread_limit");
  const std::size_t buffer_size = static_cast<std::size_t>(block_size) * n;
  std::vector<double> buffer(buffer_size * planned);
  Rcpp::NumericVector maxima(m);
  const double* const matrix_a = normals.begin();
  const double* const matrix_b = transposed_factor.begin();
  double* const out = maxima.begin();
  const double one = 1.0, zero = 0.0;
  const char trans = 'N';
  int workers_observed = 1;
  // The caller guards BLAS ordering and polls interrupts between block groups.
  for (int first = 0; first < blocks; ) {
    Rcpp::checkUserInterrupt();
    const int end = first + std::min(4 * planned, blocks - first);
    int used = 1;
    int invalid = 0;
#pragma omp parallel num_threads(planned) reduction(+:invalid)
    {
      double* scratch = buffer.data() + buffer_size * omp_get_thread_num();
#pragma omp single
      used = omp_get_num_threads();
#pragma omp for schedule(static)
      for (int block = first; block < end; ++block) {
        const int offset = block * block_size;
        const int rows = std::min(block_size, m - offset);
        F77_CALL(dgemm)(&trans, &trans, &rows, &n, &k, &one,
                        matrix_a + offset, &m, matrix_b, &k, &zero,
                        scratch, &rows FCONE FCONE);
        std::fill(out + offset, out + offset + rows, 0.0);
        for (int j = 0; j < n; ++j) {
          const double* values = scratch + static_cast<std::size_t>(j) * rows;
          for (int row = 0; row < rows; ++row) {
            const double value = std::fabs(values[row]);
            if (!std::isfinite(value)) ++invalid;
            out[offset + row] = std::max(out[offset + row], value);
          }
        }
        for (int row = 0; row < rows; ++row) {
          const int index = offset + row;
          out[index] *= out[index];
        }
      }
    }
    if (invalid) return fallback("reference_nonfinite");
    workers_observed = std::max(workers_observed, used);
    if (first == 0 && used < 2) return fallback("native_thread_limit");
    first = end;
  }
  Rcpp::checkUserInterrupt();
  return Rcpp::List::create(Rcpp::_["reference"] = maxima,
                            Rcpp::_["used_workers"] = workers_observed,
                            Rcpp::_["reason"] = "parallel_completed");
#else
  (void) normals; (void) transposed_factor; (void) requested;
  return fallback("openmp_unavailable");
#endif
}
