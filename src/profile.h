#pragma once

#include "l1IPM.h"

#include <functional>
#include <limits>
#include <string>

enum class OuterPenaltyKind {
  none,
  l1,
  scad
};

enum class MultiplierPenaltyKind {
  l1,
  scad
};

struct KKTDiagnostics {
  bool passed{false};
  bool raw_passed{false};
  bool scale_invariant_passed{false};
  bool domain_valid{false};
  double residual{std::numeric_limits<double>::infinity()};
  double threshold{0.0};
  double scale_invariant_residual{std::numeric_limits<double>::infinity()};
  double scale_invariant_threshold{0.0};
  double active_residual{0.0};
  double inactive_residual{0.0};
};

struct OuterDiagnostics {
  bool passed{false};
  double residual{std::numeric_limits<double>::infinity()};
  double threshold{0.0};
  double active_residual{0.0};
  double inactive_residual{0.0};
  double proximal_mapping_residual{std::numeric_limits<double>::infinity()};
  double diagnostic_step{0.0};
  double projection_residual{std::numeric_limits<double>::infinity()};
  std::string parameter_space{"unconstrained"};
};

struct ProfileState {
  arma::mat moments;
  arma::vec lambda;
  arma::vec multiplier_penalty_weights;
  double smooth_objective{std::numeric_limits<double>::quiet_NaN()};
  double total_objective{std::numeric_limits<double>::quiet_NaN()};
  bool inner_solver_converged{false};
  std::size_t inner_iterations{0};
  std::string inner_status{"not_started"};
  std::string inner_core_status{"not_started"};
  std::string inner_route_stage{"not_started"};
  std::size_t inner_route_attempts{0};
  bool inner_fallback_used{false};
  std::size_t inner_warm_start_uses{0};
  bool inner_unbounded{false};
  bool inner_boundedness_checked{false};
  double inner_boundedness_margin{std::numeric_limits<double>::quiet_NaN()};
  std::string multiplier_penalty{"L1"};
  std::string multiplier_solver{"convex_IPM"};
  std::size_t inner_majorization_iterations{1};
  bool inner_work_limit_reached{false};
  bool inner_majorization_converged{true};
  bool inner_majorization_monotone{true};
  double inner_majorization_parameter_change{0.0};
  double inner_majorization_objective_change{0.0};
  arma::vec inner_majorization_objective_path;
  bool inner_zero_cleanup_attempted{false};
  bool inner_zero_cleanup_accepted{false};
  std::size_t inner_zero_cleanup_count{0};
  double inner_zero_cleanup_max_abs{0.0};
  double inner_zero_cleanup_objective_change{0.0};
  bool inner_active_polish_attempted{false};
  bool inner_active_polish_accepted{false};
  bool inner_active_polish_converged{false};
  std::size_t inner_active_polish_iterations{0};
  double inner_active_polish_initial_residual{0.0};
  double inner_active_polish_final_residual{0.0};
  double inner_active_polish_objective_change{0.0};
  std::string inner_active_polish_status{"not_attempted"};
  KKTDiagnostics inner_kkt;
};

class PenaltyOperator {
 public:
  PenaltyOperator();
  PenaltyOperator(OuterPenaltyKind kind,
                  double tuning,
                  double shape,
                  const arma::vec& weights);

  void validate(std::size_t dimension) const;
  double value(const arma::vec& parameter, double n) const;
  arma::vec proximal_map(const arma::vec& point,
                         double step,
                         double n) const;
  arma::vec proximal_map(const arma::vec& point,
                         const arma::vec& steps,
                         double n,
                         double bound = std::numeric_limits<double>::infinity(),
                         std::size_t bounded_coordinates = 0) const;
  double active_gradient(double coordinate,
                         std::size_t index,
                         double n) const;
  double zero_kkt_bound(std::size_t index, double n) const;
  double curvature_safe_step(double n) const;
  arma::uvec penalized_coordinates() const;
  std::string name() const;
  const arma::vec& weights() const;
  double tuning() const;
  double shape() const;

 private:
  OuterPenaltyKind kind_{OuterPenaltyKind::none};
  double tuning_{0.0};
  double shape_{3.7};
  arma::vec weights_;
};

struct ProfileAdapter {
  std::string name;
  std::string stage;
  std::string objective;
  std::string penalty_label;
  std::string parameter_map{"theta"};
  std::string multiplier_weight_rule{"all_moments_equal"};
  MultiplierPenaltyKind multiplier_penalty_kind{MultiplierPenaltyKind::l1};
  double multiplier_penalty_shape{3.7};
  std::string theta_penalty{"none"};
  std::string parameter_space{"unconstrained"};
  double parameter_bound{std::numeric_limits<double>::infinity()};
  std::size_t parameter_dimension{0};
  std::size_t theta_dimension{0};
  std::size_t auxiliary_dimension{0};
  bool paper_contract_verified{true};
  MomentFun moment_map;
  std::function<bool(arma::vec&, const arma::vec&, const ProfileState&,
                     double, double, const std::function<void(arma::vec&)>&)>
    fixed_multiplier_gradient;
  PenaltyOperator penalty;
  arma::vec multiplier_penalty_weights;
  std::function<arma::vec(const arma::vec&, const arma::mat&)>
    multiplier_weight_map;
  std::function<arma::vec(const arma::vec&)> projection;

  void validate_parameter(const arma::vec& parameter) const;
  arma::mat moment_matrix(const arma::vec& parameter) const;
  arma::vec resolve_multiplier_penalty_weights(
      const arma::vec& parameter,
      const arma::mat& moments) const;
  void configure_workspace(IPMWorkspace& workspace,
                           const arma::vec& weights) const;
  double smooth_objective(const arma::vec& lambda,
                          const arma::mat& moments,
                          const arma::vec& weights,
                          double nu,
                          double threshold) const;
  arma::vec multiplier_surrogate_weights(
      const arma::vec& lambda,
      const arma::vec& base_weights,
      double nu) const;
  std::string multiplier_penalty_name() const;
  std::string multiplier_solver_name() const;
  arma::vec proximal_step(const arma::vec& point, const arma::vec& steps, double n) const;
  double coordinate_bound(std::size_t index) const;
  arma::vec project(const arma::vec& parameter) const;
  double projection_residual(const arma::vec& parameter) const;
  Rcpp::List descriptor(bool backend_active) const;
};

ProfileAdapter make_correct_specification_profile(MomentFun moment_fun,
                                                  std::size_t dimension,
                                                  double tuning,
                                                  double scad_shape = 3.7,
                                                  MultiplierPenaltyKind multiplier_penalty =
                                                    MultiplierPenaltyKind::l1,
                                                  double multiplier_scad_shape = 3.7);

ProfileAdapter make_known_validity_profile(
    MomentFun moment_fun,
    std::size_t theta_dimension,
    std::size_t moment_dimension,
    const arma::uvec& correct_indices,
    const arma::uvec& uncertain_indices,
    double pi,
    bool penalize_theta,
    double scad_shape = 3.7,
    MultiplierPenaltyKind multiplier_penalty =
      MultiplierPenaltyKind::scad,
    double multiplier_scad_shape = 3.7);

ProfileAdapter make_unknown_validity_profile(
    const std::string& stage,
    MomentFun moment_fun,
    std::size_t theta_dimension,
    std::size_t moment_dimension,
    double pi,
    double tau,
    const arma::vec& initial_theta = arma::vec(),
    double adaptive_floor = 0.0,
    bool penalize_theta = false,
    double scad_shape = 3.7);

KKTDiagnostics profile_inner_kkt_diagnostics(
    const arma::mat& moments,
    const arma::vec& lambda,
    double nu,
    const arma::vec& multiplier_penalty_weights,
    double zero_tolerance,
    double absolute_tolerance,
    double relative_tolerance,
    double scale_floor = 1e-12,
    MultiplierPenaltyKind multiplier_penalty =
      MultiplierPenaltyKind::l1,
    double multiplier_scad_shape = 3.7);

ProfileState evaluate_profile(const arma::vec& parameter,
                              const ProfileAdapter& profile,
                              double nu,
                              const SolverOpts& opt,
                              LambdaSolver lambda_solver,
                              IPMWorkspace& workspace);

arma::vec profile_envelope_gradient(const arma::vec& parameter,
                                    const ProfileState& state,
                                    const ProfileAdapter& profile,
                                    double nu,
                                    double relative_step);

OuterDiagnostics profile_outer_diagnostics(const arma::vec& parameter,
                                           const arma::vec& gradient,
                                           const ProfileAdapter& profile,
                                           double n,
                                           const SolverOpts& opt);
