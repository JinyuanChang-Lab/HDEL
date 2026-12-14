#include "profile.h"

#include "prox.h"
#include "scad.h"
#include "utils.h"

#include <algorithm>
#include <cmath>

namespace {

double sign_value(double value) {
  return (value > 0.0) - (value < 0.0);
}

double scad_derivative_magnitude(double absolute_value,
                                 double tuning,
                                 double shape) {
  if (!(tuning > 0.0)) return 0.0;
  if (absolute_value <= tuning) return tuning;
  if (absolute_value <= shape * tuning) {
    return std::max(shape * tuning - absolute_value, 0.0) /
      (shape - 1.0);
  }
  return 0.0;
}

struct ActivePolishResult {
  arma::vec lambda;
  bool attempted{false};
  bool accepted{false};
  bool converged{false};
  std::size_t iterations{0};
  double initial_residual{0.0};
  double final_residual{0.0};
  double objective_change{0.0};
  std::string status{"not_attempted"};
};

double log_remainder(double x, double dx, double end) {
  const double ratio = dx / x;
  if (ratio < -0.5) return std::log(end) - std::log(x) - ratio;
  if (std::abs(ratio) > 1e-4) return std::log1p(ratio) - ratio;
  return ratio * ratio *
    (-0.5 + ratio * (1.0 / 3.0 + ratio * (-0.25 + ratio * 0.2)));
}

// logstar(x + dx) - logstar(x) - dlogstar(x) * dx, without cancellation.
double logstar_remainder(double x, double dx, double end, double threshold) {
  const double to_boundary = threshold - x;
  if (x >= threshold && dx >= to_boundary) return log_remainder(x, dx, end);
  if (x < threshold && dx <= to_boundary) {
    const double scaled_dx = dx / threshold;
    return -0.5 * scaled_dx * scaled_dx;
  }

  // Split a crossing at the threshold, where the two branches have equal slope.
  const double to_boundary_scaled = to_boundary / threshold;
  const double after_boundary = dx - to_boundary;
  const double after = after_boundary / threshold;
  if (x >= threshold) {
    return log_remainder(x, to_boundary, threshold) - 0.5 * after * after -
      (to_boundary / x) * after;
  }
  return -0.5 * to_boundary_scaled * to_boundary_scaled +
    log_remainder(threshold, after_boundary, end) - to_boundary_scaled * after;
}

ActivePolishResult polish_stable_scad_branch(
    const arma::vec& initial_lambda,
    const arma::mat& moments,
    const arma::vec& weights,
    double nu,
    double shape,
    double threshold,
    double zero_tolerance,
    const ProfileAdapter& profile) {
  ActivePolishResult out;
  out.lambda = initial_lambda;
  if (!(nu > 0.0) || initial_lambda.n_elem != moments.n_cols ||
      weights.n_elem != initial_lambda.n_elem) {
    out.status = "invalid_input";
    return out;
  }

  const arma::uvec active = arma::find(
    (weights == 0.0) || (arma::abs(initial_lambda) > zero_tolerance)
  );
  if (active.n_elem == 0) {
    out.status = "empty_active_set";
    return out;
  }
  if (active.n_elem > moments.n_rows) {
    out.status = "rank_deficient_active_set";
    return out;
  }

  arma::ivec segment(active.n_elem, arma::fill::zeros);
  arma::vec active_sign(active.n_elem, arma::fill::zeros);
  const double boundary_tolerance =
    64.0 * std::numeric_limits<double>::epsilon() *
    std::max(1.0, shape * nu);
  for (arma::uword k = 0; k < active.n_elem; ++k) {
    const arma::uword j = active(k);
    if (!(weights(j) > 0.0)) continue;
    const double magnitude = std::abs(initial_lambda(j));
    active_sign(k) = sign_value(initial_lambda(j));
    if (magnitude < nu - boundary_tolerance) {
      segment(k) = 1;
    } else if (magnitude > shape * nu + boundary_tolerance) {
      segment(k) = 3;
    } else {
      out.status = "unstable_scad_segment";
      return out;
    }
  }

  out.attempted = true;
  out.status = "iteration_limit";
  const arma::mat active_moments = moments.cols(active);
  arma::vec lambda = initial_lambda;
  if (!std::isfinite(profile.smooth_objective(
        lambda, moments, weights, nu, threshold))) {
    out.status = "nonfinite_initial_objective";
    return out;
  }

  const std::size_t maximum_iterations = 30;
  for (std::size_t iteration = 0; iteration <= maximum_iterations;
       ++iteration) {
    const arma::vec predictor = 1.0 + moments * lambda;
    if (!predictor.is_finite() ||
        arma::min(predictor) < threshold * (1.0 - 1e-12)) {
      out.status = "invalid_domain";
      break;
    }
    const arma::vec score =
      active_moments.t() * dlogstar(predictor, threshold) /
      static_cast<double>(moments.n_rows);
    arma::vec gradient = score;
    for (arma::uword k = 0; k < active.n_elem; ++k) {
      const arma::uword j = active(k);
      if (weights(j) > 0.0) {
        gradient(k) -= weights(j) * scad_derivative_magnitude(
          std::abs(lambda(j)), nu, shape
        ) * active_sign(k);
      }
    }
    const double residual = gradient.n_elem ?
      arma::max(arma::abs(gradient)) : 0.0;
    if (iteration == 0) out.initial_residual = residual;
    out.final_residual = residual;
    const double score_scale = std::max(
      std::max(score.n_elem ? arma::max(arma::abs(score)) : 0.0, nu),
      1.0
    );
    const double polish_tolerance = std::max(
      1e-12 * score_scale,
      128.0 * std::numeric_limits<double>::epsilon() * score_scale
    );
    if (residual <= polish_tolerance) {
      out.converged = true;
      out.status = "active_score_tolerance";
      break;
    }
    if (iteration == maximum_iterations) break;

    const arma::vec curvature =
      -d2logstar(predictor, threshold) /
      static_cast<double>(moments.n_rows);
    arma::mat weighted_moments = active_moments;
    weighted_moments.each_col() %= curvature;
    const arma::mat negative_hessian =
      active_moments.t() * weighted_moments;
    arma::vec direction;
    const bool solved = arma::solve(
      direction, negative_hessian, gradient,
      arma::solve_opts::likely_sympd + arma::solve_opts::no_approx
    );
    if (!solved || !direction.is_finite()) {
      out.status = "singular_active_hessian";
      break;
    }

    bool step_accepted = false;
    for (std::size_t backtrack = 0; backtrack < 40; ++backtrack) {
      const double step = std::pow(0.5, static_cast<double>(backtrack));
      arma::vec trial = lambda;
      trial.elem(active) += step * direction;
      bool stable = true;
      for (arma::uword k = 0; k < active.n_elem; ++k) {
        const arma::uword j = active(k);
        if (!(weights(j) > 0.0)) continue;
        const double magnitude = std::abs(trial(j));
        if (sign_value(trial(j)) != active_sign(k) ||
            (segment(k) == 1 && !(magnitude < nu)) ||
            (segment(k) == 3 && !(magnitude > shape * nu))) {
          stable = false;
          break;
        }
      }
      if (!stable) continue;
      const arma::vec trial_predictor = 1.0 + moments * trial;
      if (!trial_predictor.is_finite() ||
          arma::min(trial_predictor) < threshold * (1.0 - 1e-12)) {
        continue;
      }
      const arma::vec delta = trial.elem(active) - lambda.elem(active);
      if (!arma::any(delta != 0.0)) break;
      const arma::vec predictor_delta = active_moments * delta;
      // The penalty is affine on each accepted branch, so the gradient
      // includes its entire increment. Only the logstar remainder is needed.
      double objective_change = static_cast<double>(moments.n_rows) *
        arma::dot(gradient, delta);
      for (arma::uword i = 0; i < predictor.n_elem; ++i) {
        objective_change += logstar_remainder(
          predictor(i), predictor_delta(i), trial_predictor(i), threshold
        );
      }
      if (std::isfinite(objective_change) && objective_change >= 0.0) {
        lambda = trial;
        out.objective_change += objective_change;
        step_accepted = true;
        ++out.iterations;
        break;
      }
    }
    if (!step_accepted) {
      out.status = "precision_line_search_stop";
      break;
    }
  }

  if (out.converged && lambda.is_finite() &&
      std::isfinite(out.objective_change) && out.objective_change >= 0.0) {
    out.lambda = lambda;
    out.accepted = true;
  }
  return out;
}

}  // namespace

PenaltyOperator::PenaltyOperator() = default;

PenaltyOperator::PenaltyOperator(OuterPenaltyKind kind,
                                 double tuning,
                                 double shape,
                                 const arma::vec& weights)
    : kind_(kind), tuning_(tuning), shape_(shape), weights_(weights) {}

void PenaltyOperator::validate(std::size_t dimension) const {
  if (weights_.n_elem != dimension || !weights_.is_finite() ||
      arma::any(weights_ < 0.0)) {
    Rcpp::stop("Penalty weights must be finite, non-negative, and match the parameter dimension.");
  }
  if (tuning_ < 0.0 || !std::isfinite(tuning_)) {
    Rcpp::stop("The outer penalty tuning parameter must be finite and non-negative.");
  }
  if (kind_ == OuterPenaltyKind::scad &&
      (!(shape_ > 2.0) || !std::isfinite(shape_))) {
    Rcpp::stop("The SCAD shape parameter must be finite and greater than two.");
  }
}

double PenaltyOperator::value(const arma::vec& parameter, double n) const {
  validate(parameter.n_elem);
  double out = 0.0;
  for (arma::uword j = 0; j < parameter.n_elem; ++j) {
    const double weight = weights_(j);
    if (!(weight > 0.0) || kind_ == OuterPenaltyKind::none) continue;
    if (kind_ == OuterPenaltyKind::l1) {
      out += n * weight * tuning_ * std::abs(parameter(j));
    } else {
      out += n * weight * scad_penalty(parameter(j), tuning_, shape_);
    }
  }
  return out;
}

arma::vec PenaltyOperator::proximal_map(const arma::vec& point,
                                        double step,
                                        double n) const {
  arma::vec steps(point.n_elem, arma::fill::value(step));
  return proximal_map(point, steps, n);
}

arma::vec PenaltyOperator::proximal_map(const arma::vec& point,
                                        const arma::vec& steps,
                                        double n, double bound,
                                        std::size_t bounded_coordinates) const {
  validate(point.n_elem);
  if (steps.n_elem != point.n_elem || !steps.is_finite() ||
      arma::any(steps <= 0.0) || !(n > 0.0) || !std::isfinite(n)) {
    Rcpp::stop("The proximal-map step and sample size must be positive and finite.");
  }
  arma::vec out = point;
  for (arma::uword j = 0; j < point.n_elem; ++j) {
    const double weight = weights_(j);
    if (!(weight > 0.0) || kind_ == OuterPenaltyKind::none) continue;
    if (kind_ == OuterPenaltyKind::l1) {
      out(j) = l1_prox_scalar(
        point(j), n * steps(j) * weight * tuning_
      );
    } else {
      out(j) = scad_prox_scalar(
        point(j), tuning_, n * steps(j) * weight, shape_,
        j < bounded_coordinates ? bound : std::numeric_limits<double>::infinity()
      );
    }
  }
  return out;
}

double PenaltyOperator::active_gradient(double coordinate,
                                        std::size_t index,
                                        double n) const {
  const double weight = weights_(index);
  if (!(weight > 0.0) || kind_ == OuterPenaltyKind::none) return 0.0;
  if (kind_ == OuterPenaltyKind::l1) {
    return n * weight * tuning_ * sign_value(coordinate);
  }
  return n * weight * scad_grad(coordinate, tuning_, shape_);
}

double PenaltyOperator::zero_kkt_bound(std::size_t index, double n) const {
  const double weight = weights_(index);
  if (!(weight > 0.0) || kind_ == OuterPenaltyKind::none) return 0.0;
  return n * weight * tuning_;
}

double PenaltyOperator::curvature_safe_step(double n) const {
  if (kind_ != OuterPenaltyKind::scad || weights_.n_elem == 0) {
    return std::numeric_limits<double>::infinity();
  }
  const double max_weight = arma::max(weights_);
  if (!(max_weight > 0.0)) {
    return std::numeric_limits<double>::infinity();
  }
  return 0.5 * (shape_ - 1.0) / (n * max_weight);
}

arma::uvec PenaltyOperator::penalized_coordinates() const {
  return arma::find(weights_ > 0.0);
}

std::string PenaltyOperator::name() const {
  if (kind_ == OuterPenaltyKind::l1) return "L1";
  if (kind_ == OuterPenaltyKind::scad) {
    const arma::uvec positive = arma::find(weights_ > 0.0);
    if (positive.n_elem > 0 &&
        !arma::all(weights_.elem(positive) == 1.0)) {
      return "weighted_SCAD";
    }
    return "SCAD";
  }
  return "none";
}

const arma::vec& PenaltyOperator::weights() const { return weights_; }
double PenaltyOperator::tuning() const { return tuning_; }
double PenaltyOperator::shape() const { return shape_; }

void ProfileAdapter::validate_parameter(const arma::vec& parameter) const {
  if (parameter.n_elem != parameter_dimension || !parameter.is_finite()) {
    Rcpp::stop("The profile parameter is non-finite or has an unexpected dimension.");
  }
  if (!moment_map) {
    Rcpp::stop("The profile does not define a moment map.");
  }
  penalty.validate(parameter_dimension);
  if (multiplier_penalty_kind == MultiplierPenaltyKind::scad &&
      (!(multiplier_penalty_shape > 2.0) ||
       !std::isfinite(multiplier_penalty_shape))) {
    Rcpp::stop("The multiplier SCAD shape parameter must be finite and greater than two.");
  }
}

arma::mat ProfileAdapter::moment_matrix(const arma::vec& parameter) const {
  validate_parameter(parameter);
  if (std::isfinite(parameter_bound) &&
      arma::any(arma::abs(parameter.head(theta_dimension)) > parameter_bound)) {
    Rcpp::stop("Moment evaluation outside the model parameter space.");
  }
  arma::mat out = moment_map(parameter);
  if (out.n_rows == 0 || out.n_cols == 0 || !out.is_finite()) {
    Rcpp::stop("The profile moment map returned a non-finite or empty matrix.");
  }
  return out;
}

arma::vec ProfileAdapter::resolve_multiplier_penalty_weights(
    const arma::vec& parameter,
    const arma::mat& moments) const {
  arma::vec weights = multiplier_penalty_weights;
  if (multiplier_weight_map) {
    weights = multiplier_weight_map(parameter, moments);
  }
  if (weights.n_elem == 0) {
    return weights;
  }
  if (weights.n_elem != moments.n_cols || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    Rcpp::stop("Invalid resolved multiplier-penalty weights in the profile.");
  }
  return weights;
}

void ProfileAdapter::configure_workspace(IPMWorkspace& workspace,
                                         const arma::vec& weights) const {
  if (weights.n_elem == 0) {
    workspace.clear_penalty_mask();
    return;
  }
  if (weights.n_elem != workspace.r || !weights.is_finite() ||
      arma::any(weights < 0.0)) {
    Rcpp::stop("Invalid multiplier-penalty weights in the profile.");
  }
  workspace.set_penalty_mask(weights);
}

double ProfileAdapter::smooth_objective(const arma::vec& lambda,
                                         const arma::mat& moments,
                                         const arma::vec& weights,
                                         double nu,
                                         double threshold) const {
  if (weights.n_elem == 0) {
    return U_beta(lambda, moments, nu, threshold);
  }
  const arma::vec predictor = 1.0 + moments * lambda;
  double penalty_value = 0.0;
  for (arma::uword j = 0; j < lambda.n_elem; ++j) {
    if (multiplier_penalty_kind == MultiplierPenaltyKind::l1) {
      penalty_value += weights(j) * nu * std::abs(lambda(j));
    } else {
      penalty_value += weights(j) * scad_penalty(
        lambda(j), nu, multiplier_penalty_shape
      );
    }
  }
  return arma::accu(logstar(predictor, threshold)) -
    static_cast<double>(moments.n_rows) * penalty_value;
}

arma::vec ProfileAdapter::multiplier_surrogate_weights(
    const arma::vec& lambda,
    const arma::vec& base_weights,
    double nu) const {
  if (base_weights.n_elem != lambda.n_elem || !base_weights.is_finite() ||
      arma::any(base_weights < 0.0)) {
    Rcpp::stop("Invalid multiplier weights for the surrogate profile.");
  }
  if (multiplier_penalty_kind == MultiplierPenaltyKind::l1) {
    return base_weights;
  }
  arma::vec out(lambda.n_elem, arma::fill::zeros);
  if (!(nu > 0.0)) return out;
  for (arma::uword j = 0; j < lambda.n_elem; ++j) {
    out(j) = base_weights(j) * scad_derivative_magnitude(
      std::abs(lambda(j)), nu, multiplier_penalty_shape
    ) / nu;
  }
  return out;
}

std::string ProfileAdapter::multiplier_penalty_name() const {
  return multiplier_penalty_kind == MultiplierPenaltyKind::scad ?
    "SCAD" : "L1";
}

std::string ProfileAdapter::multiplier_solver_name() const {
  return multiplier_penalty_kind == MultiplierPenaltyKind::scad ?
    "SCAD_LLA_with_weighted_IPM" : "convex_L1_IPM";
}

double ProfileAdapter::coordinate_bound(std::size_t index) const {
  return index < theta_dimension ? parameter_bound : std::numeric_limits<double>::infinity();
}

arma::vec ProfileAdapter::proximal_step(const arma::vec& point, const arma::vec& steps,
                                       double n) const {
  return project(penalty.proximal_map(point, steps, n, parameter_bound, theta_dimension));
}

arma::vec ProfileAdapter::project(const arma::vec& parameter) const {
  validate_parameter(parameter);
  arma::vec out = projection ? projection(parameter) : parameter;
  if (out.n_elem != parameter_dimension || !out.is_finite()) {
    Rcpp::stop("The profile projection returned an invalid parameter.");
  }
  if (std::isfinite(parameter_bound)) {
    for (std::size_t j = 0; j < theta_dimension; ++j) {
      out(j) = std::max(-parameter_bound, std::min(parameter_bound, out(j)));
    }
  }
  return out;
}

double ProfileAdapter::projection_residual(const arma::vec& parameter) const {
  const arma::vec projected = project(parameter);
  if (parameter.n_elem == 0) return 0.0;
  return arma::max(arma::abs(parameter - projected));
}

Rcpp::List ProfileAdapter::descriptor(bool backend_active) const {
  const arma::uvec coordinates = penalty.penalized_coordinates();
  Rcpp::IntegerVector one_based(coordinates.n_elem);
  for (arma::uword j = 0; j < coordinates.n_elem; ++j) {
    one_based[j] = static_cast<int>(coordinates[j] + 1);
  }
  Rcpp::List out;
  out["contract_version"] = "1.1";
  out["name"] = name;
  out["stage"] = stage;
  out["objective"] = objective;
  out["parameter_dimension"] = static_cast<int>(parameter_dimension);
  out["theta_dimension"] = static_cast<int>(theta_dimension);
  out["auxiliary_dimension"] = static_cast<int>(auxiliary_dimension);
  out["parameter_map"] = parameter_map;
  out["parameter_space"] = parameter_space;
  out["multiplier_weight_rule"] = multiplier_weight_rule;
  out["multiplier_penalty"] = multiplier_penalty_name();
  out["multiplier_solver"] = multiplier_solver_name();
  out["multiplier_scad_shape"] = multiplier_penalty_shape;
  out["fixed_multiplier_weights"] = multiplier_penalty_weights;
  out["theta_penalty"] = theta_penalty;
  out["outer_penalty"] = penalty_label.empty() ?
    penalty.name() : penalty_label;
  out["outer_tuning"] = penalty.tuning();
  out["scad_shape"] = penalty.shape();
  out["penalized_coordinates"] = one_based;
  out["penalty_weights"] = penalty.weights();
  out["paper_contract_verified"] = paper_contract_verified;
  out["shared_numerical_controls"] = true;
  out["backend_active"] = backend_active;
  return out;
}

ProfileAdapter make_correct_specification_profile(MomentFun moment_fun,
                                                  std::size_t dimension,
                                                  double tuning,
                                                  double scad_shape,
                                                  MultiplierPenaltyKind multiplier_penalty,
                                                  double multiplier_scad_shape) {
  ProfileAdapter out;
  out.name = "correct_specification";
  out.stage = "estimation";
  out.objective = "doubly_penalized_empirical_likelihood";
  out.penalty_label = "SCAD";
  out.parameter_map = "theta";
  out.multiplier_weight_rule = "all_moments_equal";
  out.multiplier_penalty_kind = multiplier_penalty;
  out.multiplier_penalty_shape = multiplier_scad_shape;
  out.theta_penalty = "SCAD";
  out.parameter_dimension = dimension;
  out.theta_dimension = dimension;
  out.auxiliary_dimension = 0;
  out.moment_map = moment_fun;
  out.penalty = PenaltyOperator(
    OuterPenaltyKind::scad,
    tuning,
    scad_shape,
    arma::vec(dimension, arma::fill::ones)
  );
  out.projection = [](const arma::vec& parameter) { return parameter; };
  return out;
}

ProfileAdapter make_known_validity_profile(
    MomentFun moment_fun,
    std::size_t theta_dimension,
    std::size_t moment_dimension,
    const arma::uvec& correct_indices,
    const arma::uvec& uncertain_indices,
    double pi,
    bool penalize_theta,
    double scad_shape,
    MultiplierPenaltyKind multiplier_penalty,
    double multiplier_scad_shape) {
  if (!penalize_theta && correct_indices.n_elem < theta_dimension) {
    Rcpp::stop(
      "The low-dimensional known-valid moment set must contain at least theta_dimension indices."
    );
  }
  for (arma::uword j = 0; j < correct_indices.n_elem; ++j) {
    if (correct_indices(j) >= moment_dimension) {
      Rcpp::stop("A correct moment index is outside the moment dimension.");
    }
  }
  for (arma::uword j = 0; j < uncertain_indices.n_elem; ++j) {
    if (uncertain_indices(j) >= moment_dimension) {
      Rcpp::stop("An uncertain moment index is outside the moment dimension.");
    }
  }
  const arma::uvec unique_correct = arma::unique(correct_indices);
  const arma::uvec unique_uncertain = arma::unique(uncertain_indices);
  if (unique_correct.n_elem != correct_indices.n_elem ||
      unique_uncertain.n_elem != uncertain_indices.n_elem) {
    Rcpp::stop("Known and uncertain moment indices must not contain duplicates.");
  }
  arma::uvec membership(moment_dimension, arma::fill::zeros);
  if (correct_indices.n_elem > 0) membership.elem(correct_indices) += 1;
  if (uncertain_indices.n_elem > 0) membership.elem(uncertain_indices) += 1;
  if (arma::any(membership != 1)) {
    Rcpp::stop(
      "Known and uncertain moment indices must be disjoint and partition all moments."
    );
  }

  const std::size_t xi_dimension = uncertain_indices.n_elem;
  const std::size_t dimension = theta_dimension + xi_dimension;
  arma::vec weights(dimension, arma::fill::zeros);
  if (penalize_theta && theta_dimension > 0) weights.head(theta_dimension).ones();
  if (xi_dimension > 0) weights.tail(xi_dimension).ones();

  ProfileAdapter out;
  out.name = "known_valid_moments";
  out.stage = "estimation";
  out.objective = penalize_theta ?
    "known_valid_moments_high_dimensional_theta" :
    "known_valid_moments_low_dimensional_theta";
  out.penalty_label = penalize_theta ? "SCAD_on_theta_and_xi" : "SCAD_on_xi";
  out.parameter_map = "theta_and_xi_for_uncertain_moments";
  out.multiplier_weight_rule = "zero_on_known_and_one_on_uncertain";
  out.multiplier_penalty_kind = multiplier_penalty;
  out.multiplier_penalty_shape = multiplier_scad_shape;
  out.theta_penalty = penalize_theta ? "SCAD" : "none";
  out.parameter_dimension = dimension;
  out.theta_dimension = theta_dimension;
  out.auxiliary_dimension = xi_dimension;
  out.moment_map = [moment_fun, theta_dimension, uncertain_indices](
      const arma::vec& parameter) {
    const arma::vec theta = parameter.head(theta_dimension);
    const arma::vec xi = parameter.tail(uncertain_indices.n_elem);
    arma::mat moments = moment_fun(theta);
    apply_xi_adjustment(moments, xi, uncertain_indices);
    return moments;
  };
  out.penalty = PenaltyOperator(
    OuterPenaltyKind::scad,
    pi,
    scad_shape,
    weights
  );
  out.multiplier_penalty_weights = arma::vec(moment_dimension, arma::fill::ones);
  if (correct_indices.n_elem > 0) {
    out.multiplier_penalty_weights.elem(correct_indices).zeros();
  }
  out.projection = [](const arma::vec& parameter) { return parameter; };
  return out;
}

ProfileAdapter make_unknown_validity_profile(
    const std::string& stage,
    MomentFun moment_fun,
    std::size_t theta_dimension,
    std::size_t moment_dimension,
    double pi,
    double tau,
    const arma::vec& initial_theta,
    double adaptive_floor,
    bool penalize_theta,
    double scad_shape) {
  if (stage != "initial" && stage != "adaptive") {
    Rcpp::stop("An unknown-validity stage must be 'initial' or 'adaptive'.");
  }
  if (tau < 0.0 || !std::isfinite(tau) || adaptive_floor < 0.0 ||
      !std::isfinite(adaptive_floor)) {
    Rcpp::stop("Unknown-validity tau and adaptive_floor must be finite and non-negative.");
  }
  if (penalize_theta) {
    Rcpp::stop(
      "The modified high-dimensional-theta penalty is not yet available in the compiled profile."
    );
  }
  if (stage == "adaptive" &&
      (initial_theta.n_elem != theta_dimension || !initial_theta.is_finite())) {
    Rcpp::stop("The adaptive stage requires a finite initial theta of the expected dimension.");
  }

  const std::size_t dimension = theta_dimension + moment_dimension;
  arma::vec outer_weights(dimension, arma::fill::zeros);
  if (moment_dimension > 0) outer_weights.tail(moment_dimension).ones();

  arma::vec fixed_lambda_weights;
  if (stage == "adaptive") {
    const arma::mat initial_moments = moment_fun(initial_theta);
    if (initial_moments.n_cols != moment_dimension || initial_moments.n_rows == 0 ||
        !initial_moments.is_finite()) {
      Rcpp::stop("The initial moment matrix is invalid for the adaptive stage.");
    }
    const arma::vec initial_means = arma::mean(initial_moments, 0).t();
    fixed_lambda_weights = arma::abs(initial_means);
    for (arma::uword j = 0; j < fixed_lambda_weights.n_elem; ++j) {
      fixed_lambda_weights(j) = std::max(fixed_lambda_weights(j), tau);
    }
    arma::vec denominators = arma::abs(initial_means);
    if (adaptive_floor > 0.0) {
      for (arma::uword j = 0; j < denominators.n_elem; ++j) {
        denominators(j) = std::max(denominators(j), adaptive_floor);
      }
    } else if (arma::any(denominators == 0.0)) {
      Rcpp::stop(
        "The literal reciprocal adaptive weight is undefined because an initial moment mean is zero."
      );
    }
    outer_weights.tail(moment_dimension) = 1.0 / denominators;
  }

  ProfileAdapter out;
  out.name = "unknown_moment_validity";
  out.stage = stage;
  out.objective = stage == "initial" ?
    "unknown_validity_initial_profile" :
    "unknown_validity_adaptive_profile";
  out.penalty_label = stage == "initial" ?
    "L1_on_xi" : "reciprocal_weighted_SCAD_on_xi";
  out.parameter_map = "theta_and_xi_for_all_moments";
  out.multiplier_weight_rule = stage == "initial" ?
    "max_abs_mean_g_theta_and_tau" : "fixed_from_theta_init";
  out.theta_penalty = "none";
  out.parameter_dimension = dimension;
  out.theta_dimension = theta_dimension;
  out.auxiliary_dimension = moment_dimension;
  out.moment_map = [moment_fun, theta_dimension, moment_dimension](
      const arma::vec& parameter) {
    const arma::vec theta = parameter.head(theta_dimension);
    const arma::vec xi = parameter.tail(moment_dimension);
    arma::mat moments = moment_fun(theta);
    if (moments.n_cols != moment_dimension || moments.n_rows == 0) {
      Rcpp::stop("The moment matrix is invalid for the unknown-validity profile.");
    }
    moments.each_row() -= xi.t();
    return moments;
  };
  out.penalty = PenaltyOperator(
    stage == "initial" ? OuterPenaltyKind::l1 : OuterPenaltyKind::scad,
    pi,
    scad_shape,
    outer_weights
  );
  if (stage == "initial") {
    out.multiplier_weight_map =
      [moment_fun, theta_dimension, moment_dimension, tau](
          const arma::vec& parameter, const arma::mat&) {
        const arma::vec theta = parameter.head(theta_dimension);
        const arma::mat original_moments = moment_fun(theta);
        if (original_moments.n_cols != moment_dimension ||
            original_moments.n_rows == 0 || !original_moments.is_finite()) {
          Rcpp::stop("The original moment matrix is invalid while resolving weights.");
        }
        arma::vec weights = arma::abs(arma::mean(original_moments, 0).t());
        for (arma::uword j = 0; j < weights.n_elem; ++j) {
          weights(j) = std::max(weights(j), tau);
        }
        return weights;
      };
  } else {
    out.multiplier_penalty_weights = fixed_lambda_weights;
  }
  out.projection = [](const arma::vec& parameter) { return parameter; };
  return out;
}

KKTDiagnostics profile_inner_kkt_diagnostics(
    const arma::mat& moments,
    const arma::vec& lambda,
    double nu,
    const arma::vec& multiplier_penalty_weights,
    double zero_tolerance,
    double absolute_tolerance,
    double relative_tolerance,
    double scale_floor,
    MultiplierPenaltyKind multiplier_penalty,
    double multiplier_scad_shape) {
  const double n = static_cast<double>(moments.n_rows);
  const double threshold = 1.0 / n;
  const arma::vec predictor = 1.0 + moments * lambda;
  const arma::vec score = moments.t() * dlogstar(predictor, threshold) / n;
  arma::vec weights(lambda.n_elem, arma::fill::ones);
  if (multiplier_penalty_weights.n_elem > 0) {
    if (multiplier_penalty_weights.n_elem != lambda.n_elem) {
      Rcpp::stop("Multiplier-penalty weights do not match lambda.");
    }
    weights = multiplier_penalty_weights;
  }

  KKTDiagnostics out;
  for (arma::uword j = 0; j < lambda.n_elem; ++j) {
    const double zero_bound = nu * weights(j);
    const double active_derivative = multiplier_penalty ==
      MultiplierPenaltyKind::scad ?
      weights(j) * scad_derivative_magnitude(
        std::abs(lambda(j)), nu, multiplier_scad_shape
      ) : zero_bound;
    double coordinate = 0.0;
    if (std::abs(lambda(j)) > zero_tolerance) {
      coordinate = std::abs(
        score(j) - active_derivative * sign_value(lambda(j))
      );
      out.active_residual = std::max(out.active_residual, coordinate);
    } else {
      coordinate = std::max(std::abs(score(j)) - zero_bound, 0.0);
      out.inactive_residual = std::max(out.inactive_residual, coordinate);
    }
    if (j == 0 || coordinate > out.residual) out.residual = coordinate;
  }
  if (lambda.n_elem == 0) out.residual = 0.0;
  const double maximum_bound = weights.n_elem ? nu * arma::max(weights) : nu;
  const double scale = std::max(
    std::max(score.n_elem ? arma::max(arma::abs(score)) : 0.0,
             maximum_bound),
    1e-12
  );
  out.threshold = absolute_tolerance + relative_tolerance * scale;
  out.raw_passed = std::isfinite(out.residual) &&
    out.residual <= out.threshold;

  arma::vec coordinate_scales =
    arma::sqrt(arma::mean(arma::square(moments), 0)).t();
  for (arma::uword j = 0; j < coordinate_scales.n_elem; ++j) {
    if (!(coordinate_scales(j) > scale_floor) ||
        !std::isfinite(coordinate_scales(j))) {
      coordinate_scales(j) = scale_floor;
    }
  }
  const arma::vec scaled_lambda = lambda % coordinate_scales;
  const arma::vec scaled_score = score / coordinate_scales;
  const arma::vec scaled_zero_bounds = nu * weights / coordinate_scales;
  double scaled_active = 0.0;
  double scaled_inactive = 0.0;
  out.scale_invariant_residual = 0.0;
  for (arma::uword j = 0; j < lambda.n_elem; ++j) {
    double coordinate = 0.0;
    if (std::abs(scaled_lambda(j)) > zero_tolerance) {
      const double active_derivative = multiplier_penalty ==
        MultiplierPenaltyKind::scad ?
        weights(j) * scad_derivative_magnitude(
          std::abs(lambda(j)), nu, multiplier_scad_shape
        ) : nu * weights(j);
      coordinate = std::abs(
        scaled_score(j) - active_derivative / coordinate_scales(j) *
          sign_value(scaled_lambda(j))
      );
      scaled_active = std::max(scaled_active, coordinate);
    } else {
      coordinate = std::max(
        std::abs(scaled_score(j)) - scaled_zero_bounds(j), 0.0
      );
      scaled_inactive = std::max(scaled_inactive, coordinate);
    }
    out.scale_invariant_residual = std::max(
      out.scale_invariant_residual, coordinate
    );
  }
  const double scaled_scale = std::max(
    std::max(scaled_score.n_elem ? arma::max(arma::abs(scaled_score)) : 0.0,
             scaled_zero_bounds.n_elem ? arma::max(scaled_zero_bounds) : 0.0),
    1e-12
  );
  out.scale_invariant_threshold = absolute_tolerance +
    relative_tolerance * scaled_scale;
  out.scale_invariant_passed = std::isfinite(out.scale_invariant_residual) &&
    out.scale_invariant_residual <= out.scale_invariant_threshold;
  out.domain_valid = predictor.is_finite() &&
    predictor.min() >= threshold * (1.0 - 1e-10);
  out.passed = out.raw_passed && out.scale_invariant_passed &&
    out.domain_valid;
  return out;
}

ProfileState evaluate_profile(const arma::vec& parameter,
                              const ProfileAdapter& profile,
                              double nu,
                              const SolverOpts& opt,
                              LambdaSolver lambda_solver,
                              IPMWorkspace& workspace) {
  ProfileState out;
  out.moments = profile.moment_matrix(parameter);
  if (out.moments.n_rows != static_cast<arma::uword>(workspace.n) ||
      out.moments.n_cols != workspace.r) {
    Rcpp::stop("The moment function returned an invalid or changing dimension.");
  }

  out.multiplier_penalty_weights =
    profile.resolve_multiplier_penalty_weights(parameter, out.moments);
  if (out.multiplier_penalty_weights.n_elem == 0) {
    out.multiplier_penalty_weights = arma::vec(
      out.moments.n_cols, arma::fill::ones
    );
  }
  out.multiplier_penalty = profile.multiplier_penalty_name();
  out.multiplier_solver = profile.multiplier_solver_name();

  std::size_t total_inner_iterations = 0;
  std::size_t total_route_attempts = 0;
  std::size_t total_warm_start_uses = 0;
  bool any_fallback = false;
  bool majorization_converged =
    profile.multiplier_penalty_kind == MultiplierPenaltyKind::l1;
  bool majorization_monotone = true;
  bool work_limit_reached = false;
  std::size_t majorization_iterations = 0;
  double majorization_parameter_change = 0.0;
  double majorization_objective_change = 0.0;
  std::vector<double> majorization_objectives;

  arma::vec surrogate_weights = out.multiplier_penalty_weights;
  arma::vec previous_lambda;
  double previous_objective = -std::numeric_limits<double>::infinity();
  const std::size_t majorization_limit =
    profile.multiplier_penalty_kind == MultiplierPenaltyKind::scad ?
    opt.scad_lla_max_iter : 1;

  // Cold-start each profile point; warm-start only its own SCAD surrogates.
  workspace.clear_warm_start();

  for (std::size_t iteration = 0; iteration < majorization_limit; ++iteration) {
    profile.configure_workspace(workspace, surrogate_weights);
    lambda_solver(out.moments, nu, opt, workspace);
    ++majorization_iterations;
    total_inner_iterations += workspace.nt_iters;
    total_route_attempts += workspace.route_attempts;
    if (workspace.warm_start_used) ++total_warm_start_uses;
    any_fallback = any_fallback || workspace.fallback_used;
    out.lambda = workspace.lam;

    if (!workspace.converged || !out.lambda.is_finite()) break;
    if (profile.multiplier_penalty_kind == MultiplierPenaltyKind::l1) break;
    workspace.set_warm_start(out.lambda);

    const double objective = profile.smooth_objective(
      out.lambda, out.moments, out.multiplier_penalty_weights,
      nu, workspace.thresh
    );
    majorization_objectives.push_back(objective);
    const KKTDiagnostics scad_kkt = profile_inner_kkt_diagnostics(
      out.moments, out.lambda, nu, out.multiplier_penalty_weights,
      opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
      opt.ipm_scale_floor, profile.multiplier_penalty_kind,
      profile.multiplier_penalty_shape
    );

    if (previous_lambda.n_elem == out.lambda.n_elem) {
      majorization_parameter_change = arma::max(arma::abs(
        out.lambda - previous_lambda
      )) / std::max(1.0, arma::max(arma::abs(previous_lambda)));
      majorization_objective_change = std::abs(
        objective - previous_objective
      ) / std::max(1.0, std::abs(previous_objective));
      const double monotonicity_tolerance =
        opt.scad_lla_objective_tol * std::max(1.0, std::abs(previous_objective));
      if (objective + monotonicity_tolerance < previous_objective) {
        majorization_monotone = false;
      }
      if (scad_kkt.passed &&
          majorization_parameter_change <= opt.scad_lla_param_tol &&
          majorization_objective_change <= opt.scad_lla_objective_tol) {
        majorization_converged = true;
        break;
      }
    }

    previous_lambda = out.lambda;
    previous_objective = objective;
    surrogate_weights = profile.multiplier_surrogate_weights(
      out.lambda, out.multiplier_penalty_weights, nu
    );
    if (total_inner_iterations >= opt.scad_lla_max_total_inner_iter) {
      work_limit_reached = true;
      break;
    }
  }

  out.inner_solver_converged = workspace.converged && majorization_converged;
  out.inner_iterations = total_inner_iterations;
  out.inner_status = workspace.stop_reason;
  if (profile.multiplier_penalty_kind == MultiplierPenaltyKind::scad &&
      workspace.converged) {
    out.inner_status = majorization_converged ? "scad_lla_converged" :
      (work_limit_reached ? "scad_lla_work_limit" :
       "scad_lla_max_iterations");
  }
  out.inner_core_status = workspace.core_stop_reason;
  out.inner_route_stage = workspace.route_stage;
  out.inner_route_attempts = total_route_attempts;
  out.inner_fallback_used = any_fallback;
  out.inner_warm_start_uses = total_warm_start_uses;
  out.inner_unbounded = workspace.unbounded_direction_detected;
  out.inner_boundedness_checked = workspace.boundedness_checked;
  out.inner_boundedness_margin = workspace.boundedness_margin;
  out.inner_majorization_iterations = majorization_iterations;
  out.inner_work_limit_reached = work_limit_reached;
  out.inner_majorization_converged = majorization_converged;
  out.inner_majorization_monotone = majorization_monotone;
  out.inner_majorization_parameter_change = majorization_parameter_change;
  out.inner_majorization_objective_change = majorization_objective_change;
  out.inner_majorization_objective_path = arma::conv_to<arma::vec>::from(
    majorization_objectives
  );

  // Tiny inactive multipliers can perturb the outer line search.
  // Zero them only after certification; retain the original if rechecks fail.
  if (profile.multiplier_penalty_kind == MultiplierPenaltyKind::scad &&
      workspace.converged && out.lambda.is_finite()) {
    const KKTDiagnostics raw_kkt = profile_inner_kkt_diagnostics(
      out.moments, out.lambda, nu, out.multiplier_penalty_weights,
      opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
      opt.ipm_scale_floor, profile.multiplier_penalty_kind,
      profile.multiplier_penalty_shape
    );
    if (raw_kkt.passed) {
      arma::vec cleaned_lambda = out.lambda;
      std::size_t cleaned_count = 0;
      double cleaned_max_abs = 0.0;
      for (arma::uword j = 0; j < cleaned_lambda.n_elem; ++j) {
        if (out.multiplier_penalty_weights(j) > 0.0 &&
            std::abs(cleaned_lambda(j)) <= opt.pg_zero_tol &&
            cleaned_lambda(j) != 0.0) {
          cleaned_max_abs = std::max(
            cleaned_max_abs, std::abs(cleaned_lambda(j))
          );
          cleaned_lambda(j) = 0.0;
          ++cleaned_count;
        }
      }
      if (cleaned_count > 0) {
        out.inner_zero_cleanup_attempted = true;
        const KKTDiagnostics cleaned_kkt = profile_inner_kkt_diagnostics(
          out.moments, cleaned_lambda, nu, out.multiplier_penalty_weights,
          opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol,
          opt.pg_inner_kkt_rel_tol, opt.ipm_scale_floor,
          profile.multiplier_penalty_kind,
          profile.multiplier_penalty_shape
        );
        if (cleaned_kkt.passed) {
          const double raw_objective = profile.smooth_objective(
            out.lambda, out.moments, out.multiplier_penalty_weights,
            nu, workspace.thresh
          );
          const double cleaned_objective = profile.smooth_objective(
            cleaned_lambda, out.moments, out.multiplier_penalty_weights,
            nu, workspace.thresh
          );
          if (std::isfinite(raw_objective) &&
              std::isfinite(cleaned_objective) &&
              cleaned_objective >= raw_objective) {
            out.lambda = cleaned_lambda;
            out.inner_zero_cleanup_accepted = true;
            out.inner_zero_cleanup_count = cleaned_count;
            out.inner_zero_cleanup_max_abs = cleaned_max_abs;
            out.inner_zero_cleanup_objective_change =
              cleaned_objective - raw_objective;
          }
        }
      }
    }
  }

  if (profile.multiplier_penalty_kind == MultiplierPenaltyKind::scad &&
      workspace.converged && out.lambda.is_finite()) {
    const ActivePolishResult polished = polish_stable_scad_branch(
      out.lambda, out.moments, out.multiplier_penalty_weights, nu,
      profile.multiplier_penalty_shape, workspace.thresh,
      opt.pg_zero_tol, profile
    );
    out.inner_active_polish_attempted = polished.attempted;
    out.inner_active_polish_converged = polished.converged;
    out.inner_active_polish_iterations = polished.iterations;
    out.inner_active_polish_initial_residual = polished.initial_residual;
    out.inner_active_polish_final_residual = polished.final_residual;
    out.inner_active_polish_objective_change = polished.objective_change;
    out.inner_active_polish_status = polished.status;
    if (polished.accepted) {
      const KKTDiagnostics polished_kkt = profile_inner_kkt_diagnostics(
        out.moments, polished.lambda, nu,
        out.multiplier_penalty_weights, opt.pg_zero_tol,
        opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
        opt.ipm_scale_floor, profile.multiplier_penalty_kind,
        profile.multiplier_penalty_shape
      );
      if (polished_kkt.passed) {
        out.lambda = polished.lambda;
        out.inner_active_polish_accepted = true;
      } else {
        out.inner_active_polish_status = "full_kkt_rejected";
      }
    }
  }

  out.inner_kkt = profile_inner_kkt_diagnostics(
    out.moments, out.lambda, nu, out.multiplier_penalty_weights,
    opt.pg_zero_tol, opt.pg_inner_kkt_abs_tol, opt.pg_inner_kkt_rel_tol,
    opt.ipm_scale_floor, profile.multiplier_penalty_kind,
    profile.multiplier_penalty_shape
  );
  out.smooth_objective = profile.smooth_objective(
    out.lambda, out.moments, out.multiplier_penalty_weights,
    nu, workspace.thresh
  );
  out.total_objective = out.smooth_objective + profile.penalty.value(
    parameter, static_cast<double>(out.moments.n_rows)
  );
  return out;
}

arma::vec profile_envelope_gradient(const arma::vec& parameter,
                                    const ProfileState& state,
                                    const ProfileAdapter& profile,
                                    double nu,
                                    double relative_step) {
  arma::vec gradient(parameter.n_elem, arma::fill::zeros);
  const double threshold = 1.0 / static_cast<double>(state.moments.n_rows);

  auto serial_gradient = [&](arma::vec& result) {
    for (arma::uword j = 0; j < parameter.n_elem; ++j) {
      const double step = relative_step * (1.0 + std::abs(parameter(j)));
      arma::vec plus = parameter;
      arma::vec minus = parameter;
      plus(j) += step;
      minus(j) -= step;
      double width = 2.0 * step;
      const double bound = profile.coordinate_bound(j);
      if (plus(j) > bound || minus(j) < -bound) {
        plus(j) = std::min(bound, plus(j));
        minus(j) = std::max(-bound, minus(j));
        width = plus(j) - minus(j);
      }
      const arma::mat plus_moments = profile.moment_matrix(plus);
      const arma::mat minus_moments = profile.moment_matrix(minus);
      if (plus_moments.n_rows != state.moments.n_rows ||
          plus_moments.n_cols != state.moments.n_cols ||
          minus_moments.n_rows != state.moments.n_rows ||
          minus_moments.n_cols != state.moments.n_cols) {
        Rcpp::stop("The moment function failed during gradient evaluation.");
      }
      const arma::vec plus_weights =
        profile.resolve_multiplier_penalty_weights(plus, plus_moments);
      const arma::vec minus_weights =
        profile.resolve_multiplier_penalty_weights(minus, minus_moments);
      const double plus_value = profile.smooth_objective(
        state.lambda, plus_moments, plus_weights, nu, threshold
      );
      const double minus_value = profile.smooth_objective(
        state.lambda, minus_moments, minus_weights, nu, threshold
      );
      result(j) = (plus_value - minus_value) / width;
    }
  };
  bool interior_probes = true;
  if (profile.fixed_multiplier_gradient && std::isfinite(profile.parameter_bound)) {
    for (std::size_t j = 0; j < profile.theta_dimension; ++j) {
      if (std::abs(parameter(j)) + relative_step * (1.0 + std::abs(parameter(j))) >
          profile.parameter_bound) { interior_probes = false; break; }
    }
  }
  if (!interior_probes || !profile.fixed_multiplier_gradient ||
      !profile.fixed_multiplier_gradient(
        gradient, parameter, state, nu, relative_step, serial_gradient)) {
    serial_gradient(gradient);
  }
  return gradient;
}

OuterDiagnostics profile_outer_diagnostics(const arma::vec& parameter,
                                           const arma::vec& gradient,
                                           const ProfileAdapter& profile,
                                           double n,
                                           const SolverOpts& opt) {
  OuterDiagnostics out;
  const double curvature_safe_step = profile.penalty.curvature_safe_step(n);
  out.diagnostic_step = std::max(
    opt.pg_min_step, std::min(opt.pg_initial_step, curvature_safe_step)
  );
  const arma::vec proximal_point = profile.proximal_step(
    parameter - out.diagnostic_step * gradient,
    arma::vec(parameter.n_elem, arma::fill::value(out.diagnostic_step)), n
  );
  out.proximal_mapping_residual = parameter.n_elem ?
    arma::max(arma::abs(parameter - proximal_point)) /
      out.diagnostic_step : 0.0;

  out.residual = 0.0;
  double maximum_zero_bound = 0.0;
  for (arma::uword j = 0; j < parameter.n_elem; ++j) {
    const double zero_bound = profile.penalty.zero_kkt_bound(j, n);
    maximum_zero_bound = std::max(maximum_zero_bound, zero_bound);
    double coordinate = 0.0;
    const double bound = profile.coordinate_bound(j);
    if (std::isfinite(bound) && std::abs(parameter(j)) >= bound) {
      const double score = gradient(j) + profile.penalty.active_gradient(parameter(j), j, n);
      coordinate = std::max(sign_value(parameter(j)) * score, 0.0);
      out.active_residual = std::max(out.active_residual, coordinate);
    } else if (std::abs(parameter(j)) > opt.pg_zero_tol) {
      coordinate = std::abs(
        gradient(j) + profile.penalty.active_gradient(parameter(j), j, n)
      );
      out.active_residual = std::max(out.active_residual, coordinate);
    } else if (zero_bound > 0.0) {
      coordinate = std::max(std::abs(gradient(j)) - zero_bound, 0.0);
      out.inactive_residual = std::max(out.inactive_residual, coordinate);
    } else {
      coordinate = std::abs(gradient(j));
      out.active_residual = std::max(out.active_residual, coordinate);
    }
    out.residual = std::max(out.residual, coordinate);
  }

  const double scale = std::max(
    std::max(gradient.n_elem ? arma::max(arma::abs(gradient)) : 0.0,
             maximum_zero_bound),
    1e-12
  );
  out.threshold = opt.pg_stationarity_abs_tol +
    opt.pg_stationarity_rel_tol * scale;
  out.projection_residual = profile.projection_residual(parameter);
  out.parameter_space = profile.parameter_space;
  out.passed = std::isfinite(out.residual) &&
    std::isfinite(out.proximal_mapping_residual) &&
    std::isfinite(out.projection_residual) &&
    out.residual <= out.threshold &&
    out.proximal_mapping_residual <= out.threshold &&
    out.projection_residual <= out.threshold;
  return out;
}
