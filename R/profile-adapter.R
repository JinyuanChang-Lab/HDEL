# Internal S4 carrier for statistical-profile metadata.
setClass(
  "ELProfileAdapter",
  slots = list(
    model = "character",
    stages = "list",
    description = "character"
  ),
  prototype = list(model = "", stages = list(), description = "")
)

setMethod("show", "ELProfileAdapter", function(object) {
  cat("HDEL Profile Adapter\n",
      "---------------------\n", sep = "")
  cat("model :", object@model, "\n")
  cat("stages:", paste(names(object@stages), collapse = ", "), "\n")
})

.profile_adapter <- function(method, penalty, misspecification = NULL,
                             multiplier_penalty = Penalty("L1")) {
  if (method %in% c("PG", "OPTIM")) {
    return(new(
      "ELProfileAdapter",
      model = "correctly_specified",
      stages = list(estimation = list(
        objective = "doubly_penalized_empirical_likelihood",
        penalty = .penalty_summary(penalty),
        multiplier_penalty = .penalty_summary(multiplier_penalty),
        multiplier_solver = if (identical(multiplier_penalty@type, "SCAD")) {
          "SCAD_LLA_with_weighted_IPM"
        } else {
          "convex_L1_IPM"
        },
        weighting = "unweighted"
      )),
      description = paste(
        "One-stage doubly penalized empirical likelihood with a shared",
        "interior-point multiplier solver and outer numerical controls."
      )
    ))
  }
  if (identical(method, "MISSPEC")) {
    if (!is.null(misspecification)) {
      if (!is(misspecification, "ELMisspecification")) {
        stop("'misspecification' must be an ELMisspecification object.", call. = FALSE)
      }
      if (identical(misspecification@model, "known_valid_moments")) {
        return(new(
          "ELProfileAdapter",
          model = "known_valid_moments",
          stages = list(estimation = list(
            objective = if (misspecification@penalize_theta) {
              "known_valid_moments_high_dimensional_theta"
            } else {
              "known_valid_moments_low_dimensional_theta"
            },
            parameter_map = "theta_and_xi_for_uncertain_moments",
            multiplier_weighting = "zero_on_known_and_one_on_uncertain",
            multiplier_penalty = "SCAD_on_uncertain_multipliers",
            multiplier_solver = "SCAD_LLA_with_weighted_IPM",
            parameter_penalty = if (misspecification@penalize_theta) {
              "SCAD_on_theta_and_xi"
            } else {
              "SCAD_on_xi"
            },
            tuning = .misspecification_summary(misspecification),
            paper_contract_verified = TRUE,
            backend_active = TRUE,
            activation_scope = if (misspecification@penalize_theta) {
              "known_validity_high_dimensional_theta"
            } else {
              "known_validity_low_dimensional_theta"
            }
          )),
          description = paste(
            "One-stage PEL profile with user-supplied known valid moments;",
            "SCAD multiplier majorization and outer SCAD proximal updates use",
            "the shared numerical framework."
          )
        ))
      }
      penalize_theta <- misspecification@penalize_theta
      stage_tail <- list(
        theta_penalty = if (penalize_theta) "modified_SCAD_type" else "none",
        tuning = .misspecification_summary(misspecification),
        paper_contract_verified = TRUE,
        backend_active = !penalize_theta,
        activation_scope = if (penalize_theta) {
          "awaiting_modified_high_dimensional_theta_penalty"
        } else "low_dimensional_theta"
      )
      return(new(
        "ELProfileAdapter",
        model = "unknown_moment_validity",
        stages = list(
          initial = c(list(
            objective = "unknown_validity_initial_profile",
            parameter_map = "theta_and_xi_for_all_moments",
            multiplier_weighting = "max_abs_mean_g_theta_and_tau",
            parameter_penalty = "L1_on_xi"
          ), stage_tail),
          adaptive = c(list(
            objective = "unknown_validity_adaptive_profile",
            parameter_map = "theta_and_xi_for_all_moments",
            multiplier_weighting = "fixed_from_theta_init",
            parameter_penalty = "reciprocal_weighted_SCAD_on_xi"
          ), stage_tail)
        ),
        description = paste(
          "Two-stage PEL profile with one auxiliary coordinate per moment;",
          if (penalize_theta) {
            "the high-dimensional-theta penalty remains inactive."
          } else {
            "the fixed-tuning low-dimensional-theta backend is active."
          }
        )
      ))
    }
    return(new(
      "ELProfileAdapter",
      model = "misspecification_compatibility",
      stages = list(compatibility = list(
        objective = "legacy_unverified_misspecification_objective",
        penalty = list(type = "legacy", label = "legacy mixed update"),
        weighting = "known-moment zero-one mask",
        paper_contract_verified = FALSE
      )),
      description = paste(
        "Single-stage compatibility backend retained for numerical comparison;",
        "it is not the verified two-stage unknown-validity estimator."
      )
    ))
  }
  if (method %in% c("MH", "MAMIS")) {
    return(new(
      "ELProfileAdapter",
      model = "sampling_based",
      stages = list(sampling = list(
        objective = "bayesian_penalized_empirical_likelihood",
        penalty = list(type = "method-defined"),
        weighting = "posterior_or_importance"
      )),
      description = "Sampling-based estimation with the common multiplier solver."
    ))
  }
  stop("Unsupported estimation method: ", method, call. = FALSE)
}

.adapter_summary <- function(adapter) {
  list(
    model = adapter@model,
    stages = adapter@stages,
    description = adapter@description
  )
}
