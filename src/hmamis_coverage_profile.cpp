#include <RcppArmadillo.h>
#include <chrono>
#include <cstring>

#include "hmamis_interval.h"
#include "parallel_fenv.h"
#include "hmamis-profile-block.h"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

using namespace hmamis_interval;

struct Proof {
  double lower{NA_REAL}, upper{NA_REAL}, gap{NA_REAL};
  bool accepted{false};
  const char* plateau{"undetermined"};
  const char* status{"invalid_candidate"};
};

struct Score {
  double lo{0}, hi{0};
  bool valid{true};
};

Score maximum_score(const arma::mat& V, const std::vector<Bounds>& x) {
  Score score;
  for (arma::uword j = 0; j < V.n_cols; ++j) {
    const Bounds term = dot(V.colptr(j), V.n_rows,
                            [&x](std::size_t i) { return x[i]; });
    if (!term.finite()) { score.valid = false; return score; }
    score.lo = std::max(score.lo, abs_lower(term));
    score.hi = std::max(score.hi, abs_upper(term));
  }
  return score;
}

double kkt_upper(const arma::mat& V, const std::vector<Bounds>& ratios,
                 const double* lambda, Bounds penalty, Bounds nu, Bounds norm,
                 Score mean_score, Bounds primal) {
  double delta = 0;
  for (arma::uword j = 0; j < V.n_cols; ++j) {
    const Bounds raw = dot(V.colptr(j), V.n_rows,
                           [&ratios](std::size_t i) { return ratios[i]; });
    if (!raw.finite()) return std::numeric_limits<double>::infinity();
    const double value = lambda[j] > 0 ? abs_upper(subtract(raw, penalty)) :
      lambda[j] < 0 ? abs_upper(add(raw, penalty)) :
      subtract(exact(abs_upper(raw)), penalty).hi;
    delta = std::max(delta, value);
  }
  // The score and L1 radius are unnormalized; delta already includes n.
  const Bounds radius = divide(
    times(exact(2), log(add(exact(1), divide(exact(mean_score.hi), penalty)))), nu);
  const Bounds remainder = times(exact(delta), add(radius, norm));
  if (!remainder.finite()) return std::numeric_limits<double>::infinity();
  return add(exact(std::max(0.0, primal.hi)), remainder).hi;
}

Proof certify(const arma::mat& Ut, const arma::mat& Vt, const arma::mat& V,
              const arma::vec& y, const double* theta, const double* lambda,
              double nu, bool logistic, double tolerance) {
  Proof proof;
  const arma::uword n = V.n_rows, p = Ut.n_rows, r = V.n_cols;
  const Bounds penalty = times(exact(n), exact(nu));
  if (!penalty.finite() || !(penalty.lo > 0)) return proof;
  const Bounds floor = reciprocal(exact(n));
  std::vector<Bounds> residual(n), inverse(n), ratios(n), weighted(n);
  std::vector<double> u(n);
  Bounds norm = exact(0);
  bool zero = true;
  for (arma::uword j = 0; j < r; ++j) {
    if (lambda[j] != 0) {
      zero = false;
      norm = add(norm, exact(std::abs(lambda[j])));
    }
  }
  for (arma::uword i = 0; i < n; ++i) {
    const Bounds eta = dot(Ut.colptr(i), p,
                           [theta](std::size_t k) { return exact(theta[k]); });
    residual[i] = subtract(exact(y[i]), logistic ? sigmoid(eta) : eta);
    if (!residual[i].finite()) return proof;
  }
  const Score mean_score = maximum_score(V, residual);
  if (!mean_score.valid) return proof;
  if (mean_score.hi <= penalty.lo) {
    proof.plateau = "inside";
    if (zero) {
      proof.lower = proof.upper = proof.gap = 0;
      proof.accepted = true;
      proof.status = "zero_multiplier_plateau";
      return proof;
    }
  } else if (mean_score.lo > penalty.hi) proof.plateau = "outside";

  Bounds primal = exact(0), sum_u = exact(0);
  for (arma::uword i = 0; i < n; ++i) {
    const Bounds fitted = dot(Vt.colptr(i), r,
                              [lambda](std::size_t j) { return exact(lambda[j]); });
    const Bounds z = add(exact(1), times(residual[i], fitted));
    if (!z.finite() || z.lo < floor.hi) {
      proof.status = "primal_domain";
      return proof;
    }
    primal = add(primal, log(z));
    inverse[i] = reciprocal(z);
    ratios[i] = times(residual[i], inverse[i]);
    u[i] = inverse[i].lo + (inverse[i].hi - inverse[i].lo) / 2;
    sum_u = add(sum_u, exact(u[i]));
    weighted[i] = times(residual[i], exact(u[i]));
  }
  primal = subtract(primal, times(penalty, norm));
  if (!primal.finite() || !sum_u.finite() || !(sum_u.lo > 0)) return proof;
  proof.lower = std::max(0.0, primal.lo);
  double upper = std::numeric_limits<double>::infinity();
  proof.status = "dual_domain";

  const Score score = maximum_score(V, weighted);
  if (score.valid) {
    const double scale = std::min(n / sum_u.hi,
      score.hi > 0 ? penalty.lo / score.hi : std::numeric_limits<double>::infinity()
    ) * (1 - 1e-10);
    if (scale > 0 && std::isfinite(scale)) {
      Bounds dual = exact(0);
      for (arma::uword i = 0; i < n; ++i) {
        u[i] *= scale;
        const Bounds witness = exact(u[i]);
        weighted[i] = times(residual[i], witness);
        dual = add(dual, subtract(subtract(witness, exact(1)), log(witness)));
      }
      const Score scaled = maximum_score(V, weighted);
      if (scaled.valid && scaled.hi <= penalty.lo && dual.finite()) {
        upper = dual.hi;
        proof.status = "gap";
      }
    }
  }

  if (upper >= proof.lower && up(upper - proof.lower) <= tolerance) {
    proof.status = "fenchel_gap";
  } else {
    const double alternative = kkt_upper(V, ratios, lambda, penalty, exact(nu),
                                         norm, mean_score, primal);
    if (alternative < upper) {
      upper = alternative;
      proof.status = "kkt_gap";
    }
  }
  if (!std::isfinite(upper) || upper < proof.lower) return proof;
  proof.upper = upper;
  proof.gap = upper == proof.lower ? 0 : outward(0, upper - proof.lower).hi;
  proof.accepted = proof.gap <= tolerance;
  if (!proof.accepted) proof.status = "gap";
  return proof;
}

} // namespace

namespace {
template<class Work>
int run_profile_wave(int count,int wanted,const Work& job) {
  int actual=0;
#ifdef _OPENMP
  HDELWorkerFloatingEnvironment caller;
  if(wanted>1 && !omp_in_parallel() && caller.capture()) {
    const int team=std::min(std::min(wanted,count),
      std::min(omp_get_num_procs(),omp_get_thread_limit()));
    if(team>1) {
#pragma omp parallel num_threads(team) reduction(+:actual)
      {
        HDELWorkerFloatingEnvironment previous;
        const bool saved=previous.capture();
        const bool ready=saved && caller.install() && usable_environment();
        bool worked=false;
#pragma omp for schedule(dynamic,1)
        for(int i=0;i<count;++i) {
          if(ready) {
            try { worked=job(i) || worked; } catch (...) {}
          }
        }
        if(worked) ++actual;
        if(saved) previous.install();
      }
    }
  }
#else
  (void)count;
  (void)wanted;
  (void)job;
#endif
  return actual;
}
}

// Workers never call R; rejected points fall back in draw order.
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_profile_block_cpp(Rcpp::List matrices,double nu,double tolerance,int workers) {
  if(matrices.size()<1 || matrices.size()>32 || workers<1 ||
     !std::isfinite(nu) || nu<=0 || !std::isfinite(tolerance) || tolerance<=0)
    Rcpp::stop("Invalid HMAMIS profile block inputs.");
  if(!usable_environment() || !hdel_hmamis::candidate_worker_reductions_safe())
    return Rcpp::List::create(Rcpp::_["enabled"]=false);
  const int count=static_cast<int>(matrices.size());
  std::vector<double*> ptr(count,nullptr);
  int n=0,r=0;
  // Materialize inputs on the caller and keep their read-only views rooted.
  for(int i=0;i<count;++i) {
    SEXP x=matrices[i];
    if(TYPEOF(x)!=REALSXP || !Rf_isMatrix(x))
      Rcpp::stop("HMAMIS profile block needs real numeric matrices.");
    Rcpp::NumericMatrix mat(x);
    if(i==0) { n=mat.nrow(); r=mat.ncol(); }
    if(n<2 || r<1 || mat.nrow()!=n || mat.ncol()!=r)
      Rcpp::stop("HMAMIS profile block contains inconsistent dimensions.");
    ptr[i]=REAL(x);
  }
  using Clock=std::chrono::steady_clock;
  const auto start=Clock::now();
  std::vector<arma::vec> candidates(count);
  std::vector<unsigned char> candidate_ok(count,0),attempted(count,0);
  const int candidate_workers=run_profile_wave(count,workers,[&](int i) {
    const arma::mat G(ptr[i],n,r,false,true);
    if(!G.is_finite()) return false;
    candidates[i]=hdel_hmamis::moment_candidate(G,nu,tolerance);
    candidate_ok[i]=candidates[i].is_finite();
    return true;
  });
  if(!candidate_workers) return Rcpp::List::create(Rcpp::_["enabled"]=false);
  const auto middle=Clock::now();
  std::vector<Proof> results(count);
  const arma::mat Ut(1,n,arma::fill::zeros);
  const arma::vec y(n,arma::fill::ones);
  const double zero=0;
  const int proof_workers=run_profile_wave(count,workers,[&](int i) {
    if(!candidate_ok[i]) return false;
    const arma::mat G(ptr[i],n,r,false,true);
    const arma::mat Gt=G.t();
    results[i]=certify(Ut,Gt,G,y,&zero,candidates[i].memptr(),nu,false,tolerance);
    attempted[i]=1;
    return true;
  });
  const auto end=Clock::now();
  Rcpp::NumericVector logK(count),lower(count),upper(count),gap(count);
  Rcpp::LogicalVector evaluated(count),certified(count),plateau(count);
  Rcpp::CharacterVector status(count);
  for(int i=0;i<count;++i) {
    const Proof& p=results[i];
    evaluated[i]=attempted[i]!=0;
    certified[i]=p.accepted;
    plateau[i]=std::strcmp(p.plateau,"inside")==0;
    lower[i]=p.lower; upper[i]=p.upper; gap[i]=p.gap;
    logK[i]=p.accepted ? (p.lower==0 ? 0 : -p.lower) : NA_REAL;
    status[i]=p.status;
  }
  return Rcpp::List::create(Rcpp::_["enabled"]=true,Rcpp::_["attempted"]=evaluated,
    Rcpp::_["certified"]=certified,Rcpp::_["plateau"]=plateau,Rcpp::_["logK"]=logK,
    Rcpp::_["lower"]=lower,Rcpp::_["upper"]=upper,Rcpp::_["gap"]=gap,Rcpp::_["status"]=status,
    Rcpp::_["candidate_workers"]=candidate_workers,Rcpp::_["proof_workers"]=proof_workers,
    Rcpp::_["candidate_seconds"]=std::chrono::duration<double>(middle-start).count(),
    Rcpp::_["proof_seconds"]=std::chrono::duration<double>(end-middle).count());
}

// Verify witnesses from the raw model, not previously rounded g(theta).
// [[Rcpp::export(rng = false)]]
Rcpp::List hmamis_coverage_profile_proof_cpp(const arma::mat& U, const arma::mat& V,
                                     const arma::vec& y, const arma::mat& draws,
                                     const arma::mat& lambda, double nu,
                                     bool logistic, double tolerance,
                                     int workers = 1) {
  if (!U.n_cols || U.n_rows < 2 || !V.n_cols || !draws.n_cols ||
      U.n_rows != V.n_rows || U.n_rows != y.n_elem || U.n_cols != draws.n_rows ||
      V.n_cols != lambda.n_rows || lambda.n_cols != draws.n_cols ||
      !U.is_finite() || !V.is_finite() || !y.is_finite() ||
      !draws.is_finite() || !lambda.is_finite() || !(nu > 0) || !std::isfinite(nu) ||
      !(tolerance > 0) || !std::isfinite(tolerance) || workers < 1 || workers > 4) {
    Rcpp::stop("Invalid structured HMAMIS profile proof inputs.");
  }
  if (!usable_environment()) {
    Rcpp::stop("Native HMAMIS interval proof requires binary64 nearest rounding and gradual underflow.");
  }
  const arma::mat Ut = U.t(), Vt = V.t();
  const int count = draws.n_cols;
  std::vector<Proof> proofs(count);
  int actual = 1;
  auto point = [&](int i) {
    proofs[i] = certify(Ut, Vt, V, y, draws.colptr(i), lambda.colptr(i),
                        nu, logistic, tolerance);
  };
#ifdef _OPENMP
  HDELWorkerFloatingEnvironment fp;
  if (workers > 1 && count > 1 && fp.capture()) {
    bool failed = false;
#pragma omp parallel num_threads(std::min(workers, count)) reduction(||:failed)
    {
      const bool ready = fp.install() && usable_environment();
      if (!ready) failed = true;
#pragma omp single
      actual = omp_get_num_threads();
#pragma omp for schedule(static)
      for (int i = 0; i < count; ++i) if (ready) point(i);
    }
    if (failed) {
      actual = 1;
      for (int i = 0; i < count; ++i) point(i);
    }
  } else
#endif
  {
    for (int i = 0; i < count; ++i) point(i);
  }
  Rcpp::NumericVector lower(count), upper(count), gap(count), logK(count);
  Rcpp::LogicalVector accepted(count);
  Rcpp::CharacterVector status(count), plateau(count);
  for (int i = 0; i < count; ++i) {
    const Proof& proof = proofs[i];
    lower[i] = proof.lower; upper[i] = proof.upper; gap[i] = proof.gap;
    accepted[i] = proof.accepted;
    logK[i] = proof.accepted ? -proof.lower : NA_REAL;
    if (proof.accepted && proof.lower == 0) logK[i] = 0;
    status[i] = proof.status; plateau[i] = proof.plateau;
  }
  return Rcpp::List::create(
    Rcpp::Named("lower") = lower, Rcpp::Named("upper") = upper,
    Rcpp::Named("gap") = gap, Rcpp::Named("logK") = logK,
    Rcpp::Named("certified") = accepted, Rcpp::Named("status") = status,
    Rcpp::Named("plateau") = plateau, Rcpp::Named("receipt") = Rcpp::List::create(
      Rcpp::Named("source") = "full_moment_native_outward_interval",
      Rcpp::Named("constraint_count") = V.n_cols, Rcpp::Named("proof_points") = count,
      Rcpp::Named("worker_count") = actual, Rcpp::Named("gap_tolerance") = tolerance
    )
  );
}
