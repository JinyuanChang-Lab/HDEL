#include "multiplier-solve.h"
#include "hmamis_interval.h"
#include <stdexcept>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace {

struct InnerKKTStatus {
  bool passed{false};
  double residual{std::numeric_limits<double>::infinity()};
  double threshold{0.0};
};

double sign_value(double value) {
  return (value > 0.0) - (value < 0.0);
}

InnerKKTStatus inner_kkt_status(const arma::vec& lambda,
                                const arma::vec& score,
                                const arma::vec& penalty_weights,
                                const SolverOpts& opt) {
  InnerKKTStatus out;
  out.residual = 0.0;
  for (arma::uword j = 0; j < lambda.n_elem; ++j) {
    const double bound = penalty_weights(j);
    const double coordinate = std::abs(lambda(j)) > opt.pg_zero_tol ?
      std::abs(score(j) - bound * sign_value(lambda(j))) :
      std::max(std::abs(score(j)) - bound, 0.0);
    out.residual = std::max(out.residual, coordinate);
  }
  const double score_scale = score.n_elem ? arma::max(arma::abs(score)) : 0.0;
  const double penalty_scale = penalty_weights.n_elem ?
    arma::max(penalty_weights) : 0.0;
  const double scale = std::max(std::max(score_scale, penalty_scale), 1e-12);
  out.threshold = opt.pg_inner_kkt_abs_tol +
    opt.pg_inner_kkt_rel_tol * scale;
  out.passed = std::isfinite(out.residual) && out.residual <= out.threshold;
  return out;
}

arma::vec moment_column_scales(const arma::mat& moments, double floor) {
  arma::vec scales = arma::sqrt(arma::mean(arma::square(moments), 0)).t();
  for (arma::uword j = 0; j < scales.n_elem; ++j) {
    if (!(scales(j) > floor) || !std::isfinite(scales(j))) scales(j) = floor;
  }
  return scales;
}

arma::vec project_to_simplex(const arma::vec& point) {
  if (point.n_elem == 0) return point;
  const arma::vec ordered = arma::sort(point, "descend");
  const arma::vec shifted_sum = arma::cumsum(ordered) - 1.0;
  arma::uword rho = 0;
  for (arma::uword j = 0; j < ordered.n_elem; ++j) {
    if (ordered(j) - shifted_sum(j) / static_cast<double>(j + 1) > 0.0) {
      rho = j;
    }
  }
  const double offset = shifted_sum(rho) / static_cast<double>(rho + 1);
  return arma::clamp(point - offset, 0.0,
                     std::numeric_limits<double>::infinity());
}

struct BoundednessCertificate {
  bool checked{false};
  bool unbounded{false};
  double margin{std::numeric_limits<double>::quiet_NaN()};
  std::size_t iterations{0};
};

// A positive Gordan margin certifies G0 * d > 0; failure proves nothing.
BoundednessCertificate detect_unpenalized_positive_direction(
    const arma::mat& unpenalized_moments,
    const SolverOpts& opt) {
  BoundednessCertificate out;
  out.checked = true;
  if (unpenalized_moments.n_cols == 0 || unpenalized_moments.n_rows == 0) {
    out.margin = 0.0;
    return out;
  }

  const arma::vec scales = moment_column_scales(
    unpenalized_moments, opt.ipm_scale_floor
  );
  arma::mat normalized = unpenalized_moments;
  normalized.each_row() /= scales.t();
  const double spectral_norm = arma::norm(normalized, 2);
  const double lipschitz = spectral_norm * spectral_norm;
  if (!(lipschitz > 0.0) || !std::isfinite(lipschitz)) {
    out.margin = 0.0;
    return out;
  }

  const arma::uword n = normalized.n_rows;
  arma::vec weights(n, arma::fill::value(1.0 / static_cast<double>(n)));
  arma::vec extrapolated = weights;
  double momentum = 1.0;
  for (std::size_t iteration = 0;
       iteration < opt.ipm_boundedness_max_iter; ++iteration) {
    const arma::vec gradient = normalized * (normalized.t() * extrapolated);
    const arma::vec next = project_to_simplex(
      extrapolated - gradient / lipschitz
    );
    const arma::vec normalized_direction = normalized.t() * next;
    const arma::vec direction = normalized_direction / scales;
    const double direct_margin =
      arma::min(unpenalized_moments * direction);
    out.iterations = iteration + 1;
    if (std::isfinite(direct_margin) &&
        direct_margin > opt.ipm_boundedness_tol) {
      out.margin = direct_margin;
      out.unbounded = true;
      return out;
    }

    const double iterate_change = arma::norm(next - weights, "inf");
    const double near_hull_tolerance = std::max(
      opt.ipm_boundedness_tol * 0.1, 100.0 * arma::datum::eps
    );
    if (arma::norm(normalized_direction, 2) <= near_hull_tolerance ||
        iterate_change <= near_hull_tolerance) {
      weights = next;
      break;
    }
    const double next_momentum =
      0.5 * (1.0 + std::sqrt(1.0 + 4.0 * momentum * momentum));
    extrapolated = next + ((momentum - 1.0) / next_momentum) *
      (next - weights);
    weights = next;
    momentum = next_momentum;
  }

  const arma::vec normalized_direction = normalized.t() * weights;
  const arma::vec direction = normalized_direction / scales;
  const arma::vec direct_margins = unpenalized_moments * direction;
  out.margin = direct_margins.min();
  out.unbounded = std::isfinite(out.margin) &&
    out.margin > opt.ipm_boundedness_tol;
  return out;
}

struct RouteAssessment {
  InnerKKTStatus raw;
  InnerKKTStatus scaled;
  bool domain_valid{false};
  double quality{std::numeric_limits<double>::infinity()};
};

RouteAssessment assess_route_candidate(const arma::mat& moments,
                                       const arma::vec& lambda,
                                       const arma::vec& penalty_weights,
                                       const arma::vec& predictor,
                                       const arma::vec& scales,
                                       const SolverOpts& opt,
                                       double threshold) {
  RouteAssessment out;
  const double n = static_cast<double>(moments.n_rows);
  const arma::vec score = moments.t() * dlogstar(predictor, threshold) / n;
  out.raw = inner_kkt_status(lambda, score, penalty_weights, opt);

  out.scaled = inner_kkt_status(
    lambda % scales, score / scales, penalty_weights / scales, opt
  );
  out.domain_valid = predictor.is_finite() &&
    predictor.min() >= threshold * (1.0 - 1e-10);

  const double raw_ratio = out.raw.residual /
    std::max(out.raw.threshold, opt.ipm_scale_floor);
  const double scaled_ratio = out.scaled.residual /
    std::max(out.scaled.threshold, opt.ipm_scale_floor);
  out.quality = std::max(raw_ratio, scaled_ratio);
  if (!out.domain_valid) out.quality += 1e6;
  if (!std::isfinite(out.quality)) {
    out.quality = std::numeric_limits<double>::infinity();
  }
  return out;
}

void initialize_ipm_workspace(IPMWorkspace& wk, double cold_value = 0.1) {
  const bool use_warm_start = wk.warm_start_available &&
    wk.warm_start_lambda.n_elem == wk.r &&
    wk.warm_start_lambda.is_finite();
  const arma::vec initial = use_warm_start ?
    wk.warm_start_lambda : arma::vec();
  wk.reset(cold_value);
  if (use_warm_start) {
    wk.lam = initial;
    wk.u = arma::abs(initial) + 1.0;
    wk.warm_start_used = true;
  }
}

void optimal_lambda_with_unpenalized_coordinates(
    const arma::mat& Gee,
    const arma::vec& penalty_weights,
    const SolverOpts& opt,
    IPMWorkspace& wk) {
  const arma::mat Geet = arma::trans(Gee);
  const arma::uvec penalized = arma::find(penalty_weights > 0.0);
  const std::size_t r = wk.r;
  const std::size_t m = penalized.n_elem;
  const double n = wk.n;
  std::size_t ls = 0;
  std::size_t nt = 0;

  wk.grad.set_size(r + m);
  wk.f.set_size(2 * m);
  wk.cg.resize(r + m);
  if (opt.preconmat == "identity") wk.diagxtx.fill(2.0 * opt.MU);
  initialize_ipm_workspace(wk, 0.1);
  arma::vec u(m, arma::fill::ones);
  if (m > 0) {
    u = arma::abs(wk.lam.elem(penalized)) + 1.0;
    wk.f.head(m) = wk.lam.elem(penalized) - u;
    wk.f.tail(m) = -wk.lam.elem(penalized) - u;
    wk.u.elem(penalized) = u;
  }
  PCGState& cg = wk.cg;
  cg.x.zeros();
  cg.iters = 0;

  double t = std::min(
    std::max(1.0, 1.0 / arma::max(penalty_weights)),
    2.0 * n / 1e-3
  );
  double step = 1000.0;
  double pcg_tol = 1e-1;
  arma::vec l_lam(r), l_u(m), l_z(wk.n), l_f(2 * m);

  for (nt = 0; nt <= opt.MAX_NT_ITER; ++nt) {
    wk.z = Gee * wk.lam + 1.0;
    const arma::vec derivative = dlogstar(wk.z, wk.thresh);
    const arma::vec score = Geet * derivative / n;
    const InnerKKTStatus kkt = inner_kkt_status(
      wk.lam, score, penalty_weights, opt
    );

    wk.primal_objective = -arma::accu(logstar(wk.z, wk.thresh)) / n +
      arma::dot(penalty_weights, arma::abs(wk.lam));
    wk.dual_objective = std::numeric_limits<double>::quiet_NaN();
    wk.duality_gap = std::numeric_limits<double>::quiet_NaN();
    wk.relative_gap = std::numeric_limits<double>::quiet_NaN();
    wk.duality_gap_available = false;
    wk.stopping_kkt_residual = kkt.residual;
    wk.stopping_kkt_threshold = kkt.threshold;
    if (kkt.passed) {
      wk.nt_iters = nt + 1;
      wk.converged = true;
      wk.stop_reason = "full_coordinate_kkt";
      if (m > 0) wk.u.elem(penalized) = u;
      return;
    }

    const double progress_measure = std::max(kkt.residual, kkt.threshold);
    if (m > 0) {
      if (step >= 0.5) {
        const double candidate = std::max(
          8.0 * std::min(2.0 * n / progress_measure, t), t
        );
        t = std::min(candidate, 1e16);
      } else if (step < 1e-5) {
        t = std::min(1.5 * t, 1e16);
      }
    }

    wk.d0 = -d2logstar(wk.z, wk.thresh) / n;
    arma::vec grad_lambda = -score;
    arma::vec q1(m), q2(m), d1(m), d2(m);
    if (m > 0) {
      const arma::vec lambda_penalized = wk.lam.elem(penalized);
      q1 = 1.0 / (u + lambda_penalized);
      q2 = 1.0 / (u - lambda_penalized);
      d1 = (arma::square(q1) + arma::square(q2)) / t;
      d2 = (arma::square(q1) - arma::square(q2)) / t;
      grad_lambda.elem(penalized) -= (q1 - q2) / t;
    }
    wk.grad.head(r) = grad_lambda;
    if (m > 0) {
      wk.grad.tail(m) = penalty_weights.elem(penalized) - (q1 + q2) / t;
    }

    if (opt.preconmat == "diag") {
      wk.tmp_r = wk.d0;
      const arma::mat Gd = Gee.each_col() % wk.tmp_r;
      wk.diagxtx = 2.0 * arma::diagvec(Geet * Gd);
    }
    arma::vec diagonal = wk.diagxtx;
    for (arma::uword j = 0; j < diagonal.n_elem; ++j) {
      if (!(diagonal(j) > 1e-12) || !std::isfinite(diagonal(j))) {
        diagonal(j) = 1e-12;
      }
    }
    arma::vec prb(m), prs(m), p1(m), p2(m), p3(m);
    if (m > 0) {
      prb = diagonal.elem(penalized) + d1;
      prs = prb % d1 - d2 % d2;
      for (arma::uword j = 0; j < prs.n_elem; ++j) {
        if (!(prs(j) > 1e-18) || !std::isfinite(prs(j))) prs(j) = 1e-18;
      }
      p1 = d1 / prs;
      p2 = d2 / prs;
      p3 = prb / prs;
    }

    const std::function<arma::vec(const arma::vec&)> preconditioner =
      [&](const arma::vec& v) {
        arma::vec out(r + m, arma::fill::zeros);
        const arma::vec v_lambda = v.head(r);
        arma::vec out_lambda = v_lambda / diagonal;
        if (m > 0) {
          const arma::vec v_u = v.tail(m);
          const arma::vec v_penalized = v_lambda.elem(penalized);
          out_lambda.elem(penalized) =
            p1 % v_penalized - p2 % v_u;
          out.tail(m) = -p2 % v_penalized + p3 % v_u;
        }
        out.head(r) = out_lambda;
        return out;
      };

    const std::function<arma::vec(const arma::vec&)> Hv =
      [&](const arma::vec& v) {
        const arma::vec v_lambda = v.head(r);
        wk.tmp_r = Gee * v_lambda;
        wk.tmp_r %= wk.d0;
        arma::vec out(r + m, arma::fill::zeros);
        arma::vec out_lambda = Geet * wk.tmp_r;
        if (m > 0) {
          const arma::vec v_u = v.tail(m);
          const arma::vec v_penalized = v_lambda.elem(penalized);
          out_lambda.elem(penalized) +=
            d1 % v_penalized + d2 % v_u;
          out.tail(m) = d2 % v_penalized + d1 % v_u;
        }
        out.head(r) = out_lambda;
        return out;
      };

    const double normg = arma::norm(wk.grad, 2);
    pcg_tol = std::min(
      1e-1,
      opt.eta * progress_measure /
        std::max(std::min(1.0, normg), 1e-12)
    );
    pcg_tol = std::max(pcg_tol, 1e-12);
    if (nt != 0 && cg.iters == 0) pcg_tol *= 0.1;
    pcg_solve(-wk.grad, Hv, preconditioner, pcg_tol, opt, cg);
    const arma::vec dl = cg.x.head(r);
    const arma::vec du = m > 0 ? cg.x.tail(m) : arma::vec();

    step = 1.0;
    const double old_barrier = m > 0 ? arma::accu(arma::log(-wk.f)) / t : 0.0;
    const double phi_old = -arma::accu(logstar(wk.z, wk.thresh)) / n +
      (m > 0 ? arma::dot(penalty_weights.elem(penalized), u) : 0.0) -
      old_barrier;
    const double gdx = arma::dot(wk.grad, cg.x);
    for (ls = 1; ls <= opt.MAX_LS_ITER; ++ls) {
      l_lam = wk.lam + step * dl;
      if (m > 0) {
        l_u = u + step * du;
        l_f.head(m) = l_lam.elem(penalized) - l_u;
        l_f.tail(m) = -l_lam.elem(penalized) - l_u;
      }
      const bool constraints_satisfied = m == 0 || arma::max(l_f) < 0.0;
      if (constraints_satisfied) {
        l_z = Gee * l_lam + 1.0;
        const double new_barrier = m > 0 ?
          arma::accu(arma::log(-l_f)) / t : 0.0;
        const double phi_new = -arma::accu(logstar(l_z, wk.thresh)) / n +
          (m > 0 ? arma::dot(penalty_weights.elem(penalized), l_u) : 0.0) -
          new_barrier;
        if (phi_new - phi_old <= opt.ALPHA * step * gdx) break;
      }
      step *= opt.BETA;
    }
    if (ls == opt.MAX_LS_ITER) break;
    wk.lam = l_lam;
    if (m > 0) {
      u = l_u;
      wk.f = l_f;
      wk.u.elem(penalized) = u;
    }
  }

  if (ls == opt.MAX_LS_ITER) {
    wk.nt_iters = nt;
    wk.converged = false;
    wk.stop_reason = "line_search_failure";
  } else if (nt == opt.MAX_NT_ITER + 1) {
    wk.nt_iters = opt.MAX_NT_ITER;
    wk.converged = false;
    wk.stop_reason = "maximum_iterations";
  }
}

}  // namespace

void optimal_lambda_core(const arma::mat& Gee,
                         double nu,
                         const SolverOpts& opt,
                         IPMWorkspace& wk,
                         bool require_all_penalized) {
  const arma::mat Geet = arma::trans(Gee);
  const std::size_t r = wk.r;
  const double n = wk.n;
  std::size_t ls = 0;
  std::size_t nt = 0;

  if (!wk.has_custom_penalty() || wk.get_penalty_mask().n_elem != r) {
    wk.clear_penalty_mask();
  }
  const arma::vec penalty_weights = nu * wk.get_penalty_mask();
  const bool all_penalty_weights_positive =
    arma::all(penalty_weights > 0.0);
  if (require_all_penalized &&
      (!all_penalty_weights_positive || !penalty_weights.is_finite())) {
    throw std::domain_error("Worker IPM requires finite positive route penalties.");
  }

  if (!all_penalty_weights_positive) {
    optimal_lambda_with_unpenalized_coordinates(
      Gee, penalty_weights, opt, wk
    );
    return;
  }

  wk.grad.set_size(2 * r);
  wk.f.set_size(2 * r);
  wk.cg.resize(2 * r);
  if (opt.preconmat == "identity") wk.diagxtx.fill(2.0 * opt.MU);
  initialize_ipm_workspace(wk, 0.1);
  PCGState& cg = wk.cg;
  cg.x.zeros();
  cg.iters = 0;
  wk.f.head(r) = wk.lam - wk.u;
  wk.f.tail(r) = -wk.lam - wk.u;

  double t = std::min(
    std::max(1.0, 1.0 / nu), 2.0 * n / 1e-3
  );
  double step = 1000.0;
  double pcg_tol = 1e-1;
  double pobj = std::numeric_limits<double>::infinity();
  double dobj = -std::numeric_limits<double>::infinity();
  double gap = std::numeric_limits<double>::quiet_NaN();
  double normg = 0.0;
  double phi_new = 0.0;
  double phi_old = 0.0;
  double gdx = 0.0;

  arma::vec l_lam(r), l_u(r), l_z(wk.n), l_f(2 * r);

  for (nt = 0; nt <= opt.MAX_NT_ITER; ++nt) {
    wk.z = Gee * wk.lam + 1.0;
    const arma::vec derivative = dlogstar(wk.z, wk.thresh);
    const arma::vec score = Geet * derivative / n;
    const InnerKKTStatus kkt = inner_kkt_status(
      wk.lam, score, penalty_weights, opt
    );

    pobj = -arma::accu(logstar(wk.z, wk.thresh)) / n +
      arma::dot(penalty_weights, arma::abs(wk.lam));

    bool gap_available = all_penalty_weights_positive &&
      arma::all(wk.z >= wk.thresh);
    if (gap_available) {
      double dual_scale = 1.0;
      for (arma::uword j = 0; j < r; ++j) {
        const double magnitude = std::abs(score(j));
        if (magnitude > penalty_weights(j)) {
          dual_scale = std::min(
            dual_scale, penalty_weights(j) / magnitude
          );
        }
      }
      const arma::vec vv = dual_scale * derivative / n;
      if (dual_scale > 0.0 && arma::all(vv > 0.0) && vv.is_finite()) {
        const double candidate = arma::accu(arma::log(n * vv)) / n +
          1.0 - arma::accu(vv);
        if (std::isfinite(candidate)) dobj = std::max(candidate, dobj);
      } else {
        gap_available = false;
      }
    }

    if (gap_available && std::isfinite(dobj)) {
      gap = pobj - dobj;
      const double objective_scale = std::max(
        std::max(std::abs(pobj), std::abs(dobj)), 1.0
      );
      if (gap >= -1e-10 * objective_scale) {
        gap = std::max(gap, 0.0);
        wk.relative_gap = gap / objective_scale;
      } else {
        gap_available = false;
      }
    }

    wk.primal_objective = pobj;
    wk.dual_objective = gap_available ? dobj :
      std::numeric_limits<double>::quiet_NaN();
    wk.duality_gap = gap_available ? gap :
      std::numeric_limits<double>::quiet_NaN();
    if (!gap_available) {
      wk.relative_gap = std::numeric_limits<double>::quiet_NaN();
    }
    wk.duality_gap_available = gap_available;
    wk.stopping_kkt_residual = kkt.residual;
    wk.stopping_kkt_threshold = kkt.threshold;

    const bool gap_target_met = gap_available &&
      std::isfinite(wk.relative_gap) &&
      wk.relative_gap <= opt.target_gap;
    if (kkt.passed && gap_target_met) {
      wk.nt_iters = nt + 1;
      wk.converged = true;
      wk.stop_reason = "kkt_and_duality_gap";
      return;
    }

    const double progress_measure = gap_available && std::isfinite(gap) ?
      std::max(gap, kkt.threshold) :
      std::max(kkt.residual, kkt.threshold);
    if (step >= 0.5) {
      t = std::max(
        8.0 * std::min(2.0 * n / progress_measure, t), t
      );
    } else if (step < 1e-5) {
      t = 1.5 * t;
    }

    wk.d0 = -d2logstar(wk.z, wk.thresh) / n;
    wk.q1 = 1.0 / (wk.u + wk.lam);
    wk.q2 = 1.0 / (wk.u - wk.lam);
    wk.d1 = (arma::square(wk.q1) + arma::square(wk.q2)) / t;
    wk.d2 = (arma::square(wk.q1) - arma::square(wk.q2)) / t;

    wk.grad.head(r) = -score - (wk.q1 - wk.q2) / t;
    wk.grad.tail(r) = penalty_weights - (wk.q1 + wk.q2) / t;

    if (opt.preconmat == "diag") {
      wk.tmp_r = wk.d0;
      const arma::mat Gd = Gee.each_col() % wk.tmp_r;
      wk.diagxtx = 2.0 * arma::diagvec(Geet * Gd);
    }
    wk.prb = wk.diagxtx + wk.d1;
    wk.prs = wk.prb % wk.d1 - wk.d2 % wk.d2;
    JacobiPrecond M{
      wk.d1 / wk.prs,
      wk.d2 / wk.prs,
      wk.prb / wk.prs
    };
    const std::function<arma::vec(const arma::vec&)> preconditioner = M;

    normg = arma::norm(wk.grad, 2);
    pcg_tol = std::min(
      1e-1,
      opt.eta * progress_measure /
        std::max(std::min(1.0, normg), 1e-12)
    );
    pcg_tol = std::max(pcg_tol, 1e-12);
    if (nt != 0 && cg.iters == 0) pcg_tol *= 0.1;

    auto Hv = [&](const arma::vec& v) -> arma::vec {
      const arma::vec v1 = v.head(r);
      const arma::vec v2 = v.tail(r);
      wk.tmp_r = Gee * v1;
      wk.tmp_r %= wk.d0;
      arma::vec Hv_r(2 * r);
      Hv_r.head(r) = Geet * wk.tmp_r + wk.d1 % v1 + wk.d2 % v2;
      Hv_r.tail(r) = wk.d2 % v1 + wk.d1 % v2;
      return Hv_r;
    };
    pcg_solve(-wk.grad, Hv, preconditioner, pcg_tol, opt, cg);
    const arma::vec dl = cg.x.head(r);
    const arma::vec du = cg.x.tail(r);

    step = 1.0;
    phi_old = -arma::accu(logstar(wk.z, wk.thresh)) / n +
      arma::dot(penalty_weights, wk.u) - arma::accu(log(-wk.f)) / t;
    gdx = arma::dot(wk.grad, cg.x);
    for (ls = 1; ls <= opt.MAX_LS_ITER; ++ls) {
      l_lam = wk.lam + step * dl;
      l_u = wk.u + step * du;
      l_f.head(r) = l_lam - l_u;
      l_f.tail(r) = -l_lam - l_u;
      if (arma::max(l_f) < 0) {
        l_z = Gee * l_lam + 1.0;
        phi_new = -arma::accu(logstar(l_z, wk.thresh)) / n +
          arma::dot(penalty_weights, l_u) -
          arma::accu(log(-l_f)) / t;
        if (phi_new - phi_old <= opt.ALPHA * step * gdx) break;
      }
      step *= opt.BETA;
    }
    if (ls == opt.MAX_LS_ITER) break;
    wk.lam = l_lam;
    wk.u = l_u;
    wk.f = l_f;
  }

  if (ls == opt.MAX_LS_ITER) {
    wk.nt_iters = nt;
    wk.converged = false;
    wk.stop_reason = "line_search_failure";
  } else if (nt == opt.MAX_NT_ITER + 1) {
    wk.nt_iters = opt.MAX_NT_ITER;
    wk.converged = false;
    wk.stop_reason = "maximum_iterations";
  }
}

void optimal_lambda(const arma::mat& Gee,
                    double nu,
                    const SolverOpts& opt,
                    IPMWorkspace& wk) {
  if (Gee.n_rows == 0 || Gee.n_cols == 0 || !Gee.is_finite() ||
      !(nu >= 0.0) || !std::isfinite(nu)) {
    Rcpp::stop("Invalid moment matrix or multiplier tuning value.");
  }
  if (wk.r != Gee.n_cols ||
      static_cast<arma::uword>(wk.n) != Gee.n_rows) {
    Rcpp::stop("IPM workspace dimensions do not match the moment matrix.");
  }

  if (!wk.has_custom_penalty() || wk.get_penalty_mask().n_elem != Gee.n_cols) {
    wk.clear_penalty_mask();
  }
  const arma::vec& original_mask = wk.get_penalty_mask();
  if (!original_mask.is_finite() || arma::any(original_mask < 0.0)) {
    Rcpp::stop("Multiplier-penalty weights must be finite and non-negative.");
  }
  optimal_lambda_prevalidated(Gee, nu, opt, wk, false);
}

bool hdel_multiplier::accept_logstar_candidate(const arma::mat& G, double nu,
    const SolverOpts& opt, const arma::vec& candidate, IPMWorkspace& wk) {
  using namespace hmamis_interval;
  if (candidate.n_elem != G.n_cols || !candidate.is_finite() ||
      !usable_environment()) return false;
  const std::size_t n = G.n_rows;
  const arma::vec weights(G.n_cols, arma::fill::value(nu));
  const arma::vec predictor_at_witness = 1.0 + G * candidate;
  const arma::vec scales = moment_column_scales(G, opt.ipm_scale_floor);
  const RouteAssessment assessment = assess_route_candidate(
    G, candidate, weights, predictor_at_witness, scales, opt, wk.thresh
  );
  if (!assessment.raw.passed || !assessment.scaled.passed || !assessment.domain_valid)
    return false;

  std::vector<Bounds> predictor(n, exact(1.0));
  Bounds norm = exact(0.0), primal = exact(0.0), summed = exact(0.0);
  for (arma::uword j = 0; j < G.n_cols; ++j) {
    const double b = candidate[j];
    if (b == 0.0) continue;
    norm = add(norm, exact(std::abs(b)));
    const double* g = G.colptr(j);
    for (std::size_t i = 0; i < n; ++i) {
      predictor[i] = add(predictor[i], times(exact(g[i]), exact(b)));
    }
  }
  std::vector<double> witness(n);
  for (std::size_t i = 0; i < n; ++i) {
    const Bounds z = predictor[i];
    if (!z.finite() || z.lo < wk.thresh) return false;
    primal = add(primal, log(z));
    const Bounds slope = reciprocal(z);
    if (!slope.finite()) return false;
    witness[i] = slope.lo + (slope.hi - slope.lo) / 2.0;
    summed = add(summed, exact(witness[i]));
  }
  const Bounds pen = times(exact(static_cast<double>(n)), exact(nu));
  primal = subtract(primal, times(pen, norm));
  if (!primal.finite() || !pen.finite() || pen.lo <= 0 ||
      !summed.finite() || summed.lo <= 0) return false;

  auto scores = [&]() {
    double high = 0;
    for (arma::uword j = 0; j < G.n_cols; ++j) {
      const Bounds score = dot(G.colptr(j), n,
        [&](std::size_t i) { return exact(witness[i]); });
      if (!score.finite()) return std::numeric_limits<double>::infinity();
      high = std::max(high, abs_upper(score));
    }
    return high;
  };
  const double high = scores();
  if (!std::isfinite(high)) return false;
  const double scale = std::min(1.0, std::min(n / summed.hi,
    high > 0 ? pen.lo / high : 1.0)) * (1.0 - 1e-10);
  if (!(scale > 0) || !std::isfinite(scale)) return false;
  Bounds dual = exact(0.0);
  for (double& u : witness) {
    u *= scale;
    // Require u*threshold <= 1 for the tangent at 1/u to bound logstar.
    if (!(u > 0) || !(times(exact(u), exact(wk.thresh)).hi <= 1.0))
      return false;
    dual = add(dual, subtract(subtract(exact(u), exact(1)), log(exact(u))));
  }
  if (scores() > pen.lo || !dual.finite() || dual.hi < primal.lo) return false;
  const double gap = divide(outward(0, dual.hi - primal.lo), exact(n)).hi;
  // The relative gap divides by at least one, so the absolute bound suffices.
  if (!std::isfinite(gap) || gap < 0 || gap > opt.target_gap) return false;

  wk.reset(0.0);
  wk.lam = candidate;
  wk.z = predictor_at_witness;
  wk.primal_objective = -U_beta(candidate, G, nu, wk.thresh) / n;
  wk.dual_objective = -divide(exact(dual.hi), exact(n)).hi;
  wk.duality_gap = gap;
  wk.relative_gap = gap / std::max(1.0,
    std::max(std::abs(wk.primal_objective), std::abs(wk.dual_objective)));
  wk.duality_gap_available = true;
  wk.stopping_kkt_residual = assessment.raw.residual;
  wk.stopping_kkt_threshold = assessment.raw.threshold;
  wk.scale_invariant_kkt_passed = assessment.scaled.passed;
  wk.scale_invariant_kkt_residual = assessment.scaled.residual;
  wk.scale_invariant_kkt_threshold = assessment.scaled.threshold;
  wk.domain_valid = true;
  wk.converged = true;
  wk.route_stage = "working_set";
  wk.route_attempts = 1;
  wk.core_stop_reason = wk.stop_reason = "checked_working_set";
  return true;
}

void optimal_lambda_prevalidated(const arma::mat& Gee,
                                 double nu,
                                 const SolverOpts& opt,
                                 IPMWorkspace& wk,
                                 bool require_all_penalized) {
  const arma::vec original_mask = wk.get_penalty_mask();
  const arma::vec original_weights = nu * original_mask;
  const arma::uvec unpenalized = arma::find(original_weights <= 0.0);
  if (require_all_penalized &&
      (unpenalized.n_elem > 0 || !original_weights.is_finite())) {
    throw std::domain_error("Worker IPM requires finite positive original penalties.");
  }
  const bool have_warm_start = wk.warm_start_available &&
    wk.warm_start_lambda.n_elem == Gee.n_cols &&
    wk.warm_start_lambda.is_finite();
  const arma::vec warm_start = have_warm_start ?
    wk.warm_start_lambda : arma::vec();

  BoundednessCertificate certificate;
  if (opt.ipm_boundedness_check && unpenalized.n_elem > 0) {
    certificate = detect_unpenalized_positive_direction(
      Gee.cols(unpenalized), opt
    );
    if (certificate.unbounded) {
      wk.reset(0.0);
      wk.set_penalty_mask(original_mask);
      wk.converged = false;
      wk.boundedness_checked = true;
      wk.unbounded_direction_detected = true;
      wk.boundedness_margin = certificate.margin;
      wk.boundedness_iterations = certificate.iterations;
      wk.route_stage = "boundedness_guard";
      wk.core_stop_reason = "not_run";
      wk.stop_reason = "unbounded_unpenalized_direction";
      return;
    }
  }

  struct RouteStage {
    bool normalized;
    std::string preconditioner;
    std::string label;
  };
  std::vector<RouteStage> stages;
  if (!opt.ipm_fallback) {
    stages.push_back({false, opt.preconmat,
                      std::string("original_") + opt.preconmat});
  } else if (opt.preconmat == "diag") {
    stages = {
      {false, "diag", "original_diag"},
      {true, "diag", "normalized_diag"},
      {true, "identity", "normalized_identity"},
      {false, "identity", "original_identity"}
    };
  } else {
    stages = {
      {false, "identity", "original_identity"},
      {true, "identity", "normalized_identity"},
      {true, "diag", "normalized_diag"},
      {false, "diag", "original_diag"}
    };
  }

  const arma::vec scales = moment_column_scales(Gee, opt.ipm_scale_floor);
  bool have_best = false;
  double best_quality = std::numeric_limits<double>::infinity();
  IPMWorkspace best;
  std::size_t attempts = 0;

  for (const RouteStage& stage : stages) {
    ++attempts;
    SolverOpts stage_opt = opt;
    stage_opt.preconmat = stage.preconditioner;
    arma::mat normalized_moments;
    arma::vec stage_mask = original_mask;
    if (stage.normalized) {
      normalized_moments = Gee;
      normalized_moments.each_row() /= scales.t();
      stage_mask /= scales;
    }
    // Copy moments only for a normalized retry.
    const arma::mat& stage_moments = stage.normalized ? normalized_moments : Gee;

    IPMWorkspace candidate(Gee.n_rows, Gee.n_cols);
    candidate.set_penalty_mask(stage_mask);
    if (have_warm_start) {
      candidate.set_warm_start(
        stage.normalized ? warm_start % scales : warm_start
      );
    }
    optimal_lambda_core(stage_moments, nu, stage_opt, candidate,
                        require_all_penalized);
    if (stage.normalized) {
      candidate.lam /= scales;
      candidate.u /= scales;
    }
    candidate.z = 1.0 + Gee * candidate.lam;
    candidate.set_penalty_mask(original_mask);

    const RouteAssessment assessment = assess_route_candidate(
      Gee, candidate.lam, original_weights, candidate.z, scales, opt, candidate.thresh
    );
    const bool core_converged = candidate.converged;
    candidate.core_stop_reason = candidate.stop_reason;
    candidate.stopping_kkt_residual = assessment.raw.residual;
    candidate.stopping_kkt_threshold = assessment.raw.threshold;
    candidate.scale_invariant_kkt_passed = assessment.scaled.passed;
    candidate.scale_invariant_kkt_residual = assessment.scaled.residual;
    candidate.scale_invariant_kkt_threshold = assessment.scaled.threshold;
    candidate.domain_valid = assessment.domain_valid;
    candidate.route_stage = stage.label;
    candidate.route_attempts = attempts;
    candidate.fallback_used = attempts > 1;
    candidate.boundedness_checked = certificate.checked;
    candidate.unbounded_direction_detected = false;
    candidate.boundedness_margin = certificate.margin;
    candidate.boundedness_iterations = certificate.iterations;
    candidate.converged = core_converged && assessment.raw.passed &&
      assessment.scaled.passed && assessment.domain_valid;

    if (candidate.converged) {
      wk = std::move(candidate);
      return;
    }
    if (!have_best || assessment.quality < best_quality) {
      best = std::move(candidate);
      best_quality = assessment.quality;
      have_best = true;
    }
  }

  if (have_best) {
    wk = std::move(best);
    wk.converged = false;
    wk.route_attempts = attempts;
    wk.fallback_used = attempts > 1;
    wk.stop_reason = "fallback_exhausted";
  } else {
    wk.reset(0.0);
    wk.set_penalty_mask(original_mask);
    wk.stop_reason = "fallback_exhausted";
    wk.route_attempts = attempts;
  }
}

// [[Rcpp::export]]
arma::mat test_lam(const arma::mat& Gee,
                   double nu) {
  const double n = Gee.n_rows;
  const std::size_t r = Gee.n_cols;
  SolverOpts opt;
  IPMWorkspace wk(n, r);
  arma::mat res(r, 5);
  for (int i = 0; i < 5; ++i) {
    hdel_multiplier::solve(Gee, nu, opt, wk);
    res.col(i) = wk.lam;
  }
  return res;
}
