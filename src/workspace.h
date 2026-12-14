#pragma once
#include <armadillo>
#include <limits>

struct SolverWorkspace {
  virtual void resize(std::size_t n_, std::size_t r_) = 0;
  virtual void reset() = 0;
  virtual ~SolverWorkspace() = default;
};

// Reuse PCG vectors across solves.
struct PCGState {
  std::size_t iters{0};
  int flag{0};
  arma::vec x, r, z, p, q;
  explicit PCGState(std::size_t dim = 0) { resize(dim); }

  void resize(std::size_t dim) {
    x.zeros(dim); r.zeros(dim); z.set_size(dim);
    p.set_size(dim); q.set_size(dim);
  }
};

// Scratch space and diagnostics for the inner Newton-IPM solve.
struct IPMWorkspace : public SolverWorkspace {
    std::size_t r = 0;
    double n = 0;
    double thresh;
    // length n
    arma::vec z, d0, tmp_r;
    // length r
    arma::vec lam, u, q1, q2, d1, d2, prb, prs, diagxtx;
    // Length 2r.
    arma::vec grad, f;
    std::string method = "IPM";
    arma::vec penalty_mask;
    bool penalty_custom{false};
    arma::vec warm_start_lambda;
    bool warm_start_available{false};
    bool warm_start_used{false};

    bool converged{false};
    std::size_t nt_iters{0};
    double primal_objective{std::numeric_limits<double>::quiet_NaN()};
    double dual_objective{std::numeric_limits<double>::quiet_NaN()};
    double duality_gap{std::numeric_limits<double>::quiet_NaN()};
    double relative_gap{std::numeric_limits<double>::quiet_NaN()};
    bool duality_gap_available{false};
    double stopping_kkt_residual{std::numeric_limits<double>::infinity()};
    double stopping_kkt_threshold{0.0};
    bool scale_invariant_kkt_passed{false};
    double scale_invariant_kkt_residual{std::numeric_limits<double>::infinity()};
    double scale_invariant_kkt_threshold{0.0};
    bool domain_valid{false};
    bool boundedness_checked{false};
    bool unbounded_direction_detected{false};
    double boundedness_margin{std::numeric_limits<double>::quiet_NaN()};
    std::size_t boundedness_iterations{0};
    std::string route_stage{"not_started"};
    std::size_t route_attempts{0};
    bool fallback_used{false};
    std::string core_stop_reason{"not_started"};
    std::string stop_reason{"not_started"};
    PCGState cg;


    IPMWorkspace() = default;

    IPMWorkspace(std::size_t n_, std::size_t r_) { resize(n_, r_); }

    void resize(std::size_t n_, std::size_t r_) override {
        n = n_; r = r_;
        z.set_size(n);   d0.set_size(n);   tmp_r.set_size(n);  diagxtx.set_size(r);
        lam.set_size(r); u.set_size(r);
        q1.set_size(r);  q2.set_size(r);   d1.set_size(r); d2.set_size(r);
        prb.set_size(r); prs.set_size(r);
        grad.set_size(2*r); f.set_size(2*r);
        thresh = 1/n;
        cg.resize(2*r);
        penalty_mask.set_size(r);
        penalty_mask.ones();
        penalty_custom = false;
        warm_start_lambda.set_size(r);
        warm_start_lambda.zeros();
        warm_start_available = false;
        warm_start_used = false;
    }
    void reset(double lam_init = 0.1) noexcept
    {
      lam.fill(lam_init);
      u.ones();
      converged  = false;
      nt_iters   = 0;
      primal_objective = std::numeric_limits<double>::quiet_NaN();
      dual_objective = std::numeric_limits<double>::quiet_NaN();
      duality_gap = std::numeric_limits<double>::quiet_NaN();
      relative_gap = std::numeric_limits<double>::quiet_NaN();
      duality_gap_available = false;
      stopping_kkt_residual = std::numeric_limits<double>::infinity();
      stopping_kkt_threshold = 0.0;
      scale_invariant_kkt_passed = false;
      scale_invariant_kkt_residual = std::numeric_limits<double>::infinity();
      scale_invariant_kkt_threshold = 0.0;
      domain_valid = false;
      boundedness_checked = false;
      unbounded_direction_detected = false;
      boundedness_margin = std::numeric_limits<double>::quiet_NaN();
      boundedness_iterations = 0;
      route_stage = "not_started";
      route_attempts = 0;
      fallback_used = false;
      warm_start_used = false;
      core_stop_reason = "running";
      stop_reason = "running";
      method = "IPM";
    }
    void reset() override { reset(0.1); }

    void set_penalty_mask(const arma::vec& mask) {
      if (mask.n_elem == r) {
        penalty_mask = mask;
        penalty_custom = true;
      } else {
        penalty_mask.set_size(r);
        penalty_mask.ones();
        penalty_custom = false;
      }
    }

    void clear_penalty_mask() {
      penalty_mask.set_size(r);
      penalty_mask.ones();
      penalty_custom = false;
    }

    const arma::vec& get_penalty_mask() const {
      return penalty_mask;
    }

    bool has_custom_penalty() const noexcept {
      return penalty_custom;
    }

    void set_warm_start(const arma::vec& value) {
      if (value.n_elem == r && value.is_finite()) {
        warm_start_lambda = value;
        warm_start_available = true;
      } else {
        clear_warm_start();
      }
    }

    void clear_warm_start() {
      warm_start_lambda.set_size(r);
      warm_start_lambda.zeros();
      warm_start_available = false;
    }
};
