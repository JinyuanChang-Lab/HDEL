#pragma once
#include <RcppArmadillo.h>
#include <climits>
#include <limits>
#include <type_traits>


#define SOLVER_OPTS_FIELDS                  \
   /* pcg */                                \
  X(pcg_max,       std::size_t,  5000)      \
  X(eta,           double,       1e-3)      \
  X(target_gap,    double,       1e-4)      \
  /* lam_solve */                                                  \
  /* IPM PARAMETERS */                                                  \
  X(MU,            double,       2.0)       \
  X(MAX_NT_ITER,   std::size_t,  400)       \
  X(preconmat,     std::string,  "identity")\
  X(ipm_fallback,  bool,         true)       \
  X(ipm_boundedness_check, bool, true)       \
  X(ipm_boundedness_max_iter, std::size_t, 500) \
  X(ipm_boundedness_tol, double, 1e-8)       \
  X(ipm_scale_floor, double, 1e-12)          \
  X(lam_thresh,     double,        1e-6)                        \
  /* LINE SEARCH PARAMETERS */                                                  \
  X(ALPHA,         double,       0.01)      \
  X(BETA,          double,       0.5)       \
  X(MAX_LS_ITER,   std::size_t,  100)       \
  /* MH sampler */                                                  \
  X(iter_sl,       std::size_t,  2000)                         \
  X(burn_in,       std::size_t,  0)                         \
  X(burn_in_auto,  bool,         true)                      \
  X(mh_thinning,   std::size_t,  1)                         \
  X(mh_proposal_scale, double,   0.0)                       \
  X(target_acc,    double,  0.234)                             \
  X(kappa,    double,  0.6)                                    \
  /* MAMIS sampler */                                                  \
  X(K_iter,    std::size_t,  13)                               \
  X(nk0,    std::size_t,  50)                             \
  X(nk_step,    std::size_t,  20)                              \
  X(mamis_batch_workers, std::size_t, 1)                  \
  X(df,    double,  3)                            \
  X(mamis_initial_covariance_scale, double, 1.0)              \
  X(eps_cov,    double,  0.01)                                 \
  X(mamis_stage_minimum_ess_fraction, double, 0.01)            \
  X(mamis_degeneracy_patience, std::size_t, 3)                 \
  X(mamis_degeneracy_action, std::string, "warn")             \
  X(mamis_covariance_condition_limit, double, 1e10)            \
  X(beta_norm,    std::string,  "inf")                      \
  X(beta_bound,   double,  std::numeric_limits<double>::infinity()) \
  /* GD optimizer */                                                  \
  X(learning_rate, double,  0.01)                              \
  X(max_iter,      std::size_t,  500)                         \
  X(tolerance,     double,  1e-6)                              \
  X(simple_fd,     bool,  true)                              \
  X(eps_adam,     double,  1e-6)                              \
  X(mom_beta1,     double,  0.9)                              \
  X(mom_beta2,     double,  0.999)                              \
  X(finite_diff_eps,     double,  1e-6)                              \
  /* deterministic proximal-gradient baseline */                     \
  X(pg_initial_step,     double,       1e-3)                         \
  X(pg_min_step,         double,       1e-12)                        \
  X(pg_backtrack,        double,       0.5)                          \
  X(pg_sufficient_decrease, double,    1e-4)                         \
  X(pg_max_backtrack,    std::size_t,  30)                           \
  X(pg_fd_relative,      double,       1e-5)                         \
  X(pg_param_tol,        double,       1e-6)                         \
  X(pg_objective_tol,    double,       1e-8)                         \
  X(pg_stationarity_abs_tol, double,   1e-4)                         \
  X(pg_stationarity_rel_tol, double,   1e-3)                         \
  X(pg_inner_kkt_abs_tol, double,      1e-4)                         \
  X(pg_inner_kkt_rel_tol, double,      1e-3)                         \
  X(pg_zero_tol,         double,       1e-6)                         \
  X(pg_max_inner_calls,  std::size_t,  1000)                         \
  X(pg_trace_interval,   std::size_t,  10)                           \
  X(pg_step_initialization, std::string, "reset")                  \
  X(pg_step_growth_interval, std::size_t, 5)                        \
  X(pg_safeguard_refresh_interval, std::size_t, 50)                 \
  X(pg_safeguard_improvement_tol, double, 1e-3)                     \
  X(pg_correction_metric, std::string, "identity")                 \
  /* optional bounded-normalized initialization accelerator */      \
  X(pg_accelerator,      std::string,  "none")                      \
  X(pg_accelerator_max_iter, std::size_t, 100)                      \
  X(pg_accelerator_learning_rate, double, 0.005)                    \
  X(pg_accelerator_clip, double, 2.0)                               \
  X(pg_accelerator_epsilon, double, 1e-8)                           \
  X(pg_accelerator_beta1, double, 0.9)                              \
  X(pg_accelerator_beta2, double, 0.995)                            \
  /* SCAD multiplier majorization */                                 \
  X(scad_lla_max_iter,   std::size_t,  50)                           \
  X(scad_lla_max_total_inner_iter, std::size_t, 5000)                \
  X(scad_lla_param_tol,  double,       1e-6)                         \
  X(scad_lla_objective_tol, double,    1e-8)                         \


struct SolverOpts {
#define X(name, type, val) type name = val;
  SOLVER_OPTS_FIELDS
#undef X
  arma::mat sampling_bounds;
  double parameter_box{std::numeric_limits<double>::infinity()};
};

template <typename T>
inline void validate_solver_option(SEXP value, const std::string& name) {
  const bool numeric = (TYPEOF(value) == INTSXP || TYPEOF(value) == REALSXP) &&
    !Rf_isFactor(value);
  const bool scalar = Rf_xlength(value) == 1 && !Rf_isArray(value);
  const char* description = "a finite numeric scalar";
  bool valid = false;
  if (std::is_same<T, bool>::value) {
    description = "TRUE or FALSE";
    valid = scalar && TYPEOF(value) == LGLSXP && LOGICAL(value)[0] != NA_LOGICAL;
  } else if (std::is_same<T, std::string>::value) {
    description = "one non-missing string";
    valid = scalar && TYPEOF(value) == STRSXP && STRING_ELT(value, 0) != NA_STRING;
  } else if (scalar && numeric) {
    const double number = Rf_asReal(value);
    valid = std::isfinite(number);
    if (name == "beta_bound" && number == std::numeric_limits<double>::infinity()) {
      valid = true;
    }
    if (std::is_same<T, std::size_t>::value) {
      valid = valid && number >= 0 && number <= INT_MAX &&
        number == std::floor(number);
    }
  }
  if (std::is_same<T, std::size_t>::value) {
    description = "a non-negative integer within R's integer range";
  }
  if (!valid) Rcpp::stop("solveropt$%s must be %s.", name.c_str(), description);
}

inline void fill_from_list(SolverOpts& dst, const Rcpp::List& src,
                           bool validate = false)
{
  const SEXP box = src.attr("hdel_parameter_bound");
  if (!Rf_isNull(box)) {
    dst.parameter_box = Rcpp::as<double>(box);
    if (!std::isfinite(dst.parameter_box) || !(dst.parameter_box > 0.0)) {
      Rcpp::stop("The model parameter box must have a positive finite half-width.");
    }
  }
  SEXP nm_sexp = src.names();
  if (Rf_isNull(nm_sexp)) return;
  Rcpp::CharacterVector nms = src.names();
    for (int i = 0; i < nms.size(); ++i) {
        std::string k = Rcpp::as<std::string>(nms[i]);

        if (k == "burn_in") {
          if (validate) validate_solver_option<std::size_t>(src[i], k);
          dst.burn_in = Rcpp::as<std::size_t>(src[i]);
          dst.burn_in_auto = false;
          continue;
        }

#define X(name, type, val)                      \
        if (k == #name) {                       \
            if (validate) validate_solver_option<type>(src[i], k); \
            dst.name = Rcpp::as<type>(src[i]);  \
            continue;                           \
        }
        SOLVER_OPTS_FIELDS
#undef X

        Rcpp::stop("Unknown solveropt option '%s'.", k.c_str());
    }
}
inline void finalize_solver_opts(SolverOpts& opt)
{
  if (opt.burn_in_auto)
    opt.burn_in = opt.iter_sl / 2;

  if (opt.burn_in >= opt.iter_sl) {
    Rcpp::stop("burn_in must be smaller than the MH iteration count.");
  }

  if (opt.iter_sl < 1 || opt.mh_thinning < 1 ||
      opt.mh_thinning > opt.iter_sl - opt.burn_in ||
      opt.K_iter < 1 || opt.nk0 < 1 ||
      opt.mamis_batch_workers < 1 || opt.mamis_batch_workers > 4 ||
      !(opt.target_acc > 0.0 && opt.target_acc < 1.0) ||
      !(opt.kappa > 0.0 && opt.kappa <= 1.0) ||
      !(opt.mh_proposal_scale >= 0.0) ||
      !std::isfinite(opt.mh_proposal_scale) ||
      !(opt.df > 2.0) || !std::isfinite(opt.df) ||
      !(opt.mamis_initial_covariance_scale > 0.0) ||
      !std::isfinite(opt.mamis_initial_covariance_scale) ||
      !(opt.eps_cov > 0.0) || !std::isfinite(opt.eps_cov) ||
      !(opt.mamis_stage_minimum_ess_fraction >= 0.0 &&
        opt.mamis_stage_minimum_ess_fraction <= 1.0) ||
      !std::isfinite(opt.mamis_stage_minimum_ess_fraction) ||
      opt.mamis_degeneracy_patience < 1 ||
      (opt.mamis_degeneracy_action != "warn" &&
       opt.mamis_degeneracy_action != "stop") ||
      !(opt.mamis_covariance_condition_limit > 1.0) ||
      !std::isfinite(opt.mamis_covariance_condition_limit) ||
      !(opt.beta_bound > 0.0) ||
      (opt.beta_norm != "inf" && opt.beta_norm != "l1" &&
       opt.beta_norm != "l2")) {
    Rcpp::stop("Invalid MH or MAMIS sampling controls.");
  }

  if (!(opt.pg_initial_step > 0.0) || !(opt.pg_min_step > 0.0) ||
      opt.pg_min_step > opt.pg_initial_step ||
      !(opt.pg_backtrack > 0.0 && opt.pg_backtrack < 1.0) ||
      !(opt.pg_sufficient_decrease >= 0.0 &&
        opt.pg_sufficient_decrease < 1.0) ||
      opt.pg_max_backtrack < 1 || !(opt.pg_fd_relative > 0.0) ||
      opt.pg_param_tol < 0.0 || opt.pg_objective_tol < 0.0 ||
      opt.pg_stationarity_abs_tol < 0.0 ||
      opt.pg_stationarity_rel_tol < 0.0 ||
      opt.pg_inner_kkt_abs_tol < 0.0 ||
      opt.pg_inner_kkt_rel_tol < 0.0 || opt.pg_zero_tol < 0.0 ||
      opt.pg_max_inner_calls < 1 || opt.pg_trace_interval < 1 ||
      opt.scad_lla_max_iter < 1 ||
      opt.scad_lla_max_total_inner_iter < 1 ||
      opt.scad_lla_param_tol < 0.0 ||
      opt.scad_lla_objective_tol < 0.0) {
    Rcpp::stop("Invalid deterministic proximal-gradient controls.");
  }

  if ((opt.pg_accelerator != "none" &&
       opt.pg_accelerator != "bounded_normalized") ||
      opt.pg_accelerator_max_iter < 1 ||
      !(opt.pg_accelerator_learning_rate > 0.0) ||
      !(opt.pg_accelerator_clip >= 1.0) ||
      !(opt.pg_accelerator_epsilon > 0.0) ||
      !(opt.pg_accelerator_beta1 >= 0.0 && opt.pg_accelerator_beta1 < 1.0) ||
      !(opt.pg_accelerator_beta2 >= 0.0 && opt.pg_accelerator_beta2 < 1.0)) {
    Rcpp::stop("Invalid bounded-normalized accelerator controls.");
  }

  if (opt.pg_step_initialization != "reset" &&
      opt.pg_step_initialization != "previous" &&
      opt.pg_step_initialization != "controlled" &&
      opt.pg_step_initialization != "safeguarded") {
    Rcpp::stop(
      "pg_step_initialization must be 'reset', 'previous', 'controlled', "
      "or 'safeguarded'."
    );
  }
  if (opt.pg_step_growth_interval < 1) {
    Rcpp::stop("pg_step_growth_interval must be positive.");
  }
  if (opt.pg_safeguard_refresh_interval < 1 ||
      !(opt.pg_safeguard_improvement_tol >= 0.0) ||
      !(opt.pg_safeguard_improvement_tol < 1.0) ||
      !std::isfinite(opt.pg_safeguard_improvement_tol)) {
    Rcpp::stop("Invalid safeguarded step-refresh controls.");
  }
  if (opt.pg_correction_metric != "identity" &&
      opt.pg_correction_metric != "frozen_accelerator") {
    Rcpp::stop(
      "pg_correction_metric must be 'identity' or 'frozen_accelerator'."
    );
  }
  if (opt.pg_correction_metric == "frozen_accelerator" &&
      opt.pg_accelerator != "bounded_normalized") {
    Rcpp::stop(
      "pg_correction_metric = 'frozen_accelerator' requires "
      "pg_accelerator = 'bounded_normalized'."
    );
  }
  if (opt.pg_accelerator != "none" &&
      opt.pg_accelerator_max_iter + 1 >= opt.pg_max_inner_calls) {
    Rcpp::stop(
      "pg_max_inner_calls must leave work for deterministic stationarity correction."
    );
  }

  if (opt.preconmat != "identity" && opt.preconmat != "diag") {
    Rcpp::stop("preconmat must be either 'identity' or 'diag'.");
  }
  if (opt.ipm_boundedness_max_iter < 1 ||
      !(opt.ipm_boundedness_tol > 0.0) ||
      !std::isfinite(opt.ipm_boundedness_tol) ||
      !(opt.ipm_scale_floor > 0.0) || !std::isfinite(opt.ipm_scale_floor)) {
    Rcpp::stop("Invalid IPM fallback or boundedness controls.");
  }
}


