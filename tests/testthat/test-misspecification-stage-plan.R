make_stage_plan_problem <- function(validity = c("known", "unknown")) {
  validity <- match.arg(validity)
  set.seed(831)
  x <- matrix(stats::rnorm(60L * 3L), nrow = 60L)
  moment <- Moment(
    g = function(theta, x) {
      cbind(
        x[, 1L] - theta[1L],
        x[, 2L] - theta[1L],
        x[, 3L] - theta[1L]
      )
    },
    x = x
  )
  specification <- if (identical(validity, "known")) {
    Misspecification(
      xi_tuning = 0.04,
      lambda_tuning = 0.07,
      valid_moments = 1L,
      penalize_theta = FALSE
    )
  } else {
    Misspecification(
      xi_tuning = 0.04,
      lambda_tuning = 0.07,
      validity = "unknown",
      penalize_theta = FALSE
    )
  }
  ELproblem(
    moment,
    theta0 = c(mu = 0),
    method = "MISSPEC",
    misspecification = specification
  )
}

test_that("misspecification plans separate statistical stages from profiles", {
  known_problem <- make_stage_plan_problem("known")
  unknown_problem <- make_stage_plan_problem("unknown")
  known <- HDEL:::.make_misspecification_plan(known_problem)
  unknown <- HDEL:::.make_misspecification_plan(unknown_problem)

  expect_s3_class(known, "HDELMisspecificationPlan")
  expect_identical(known$model, "known_valid_moments")
  expect_identical(known$statistical_stages, 1L)
  expect_named(known$stages, "estimation")
  expect_identical(known$stages$estimation$profile, "known_validity")
  expect_identical(known$stages$estimation$xi_index, 2:3)
  expect_false(known$stages$estimation$requires_transition)

  expect_s3_class(unknown, "HDELMisspecificationPlan")
  expect_identical(unknown$model, "unknown_moment_validity")
  expect_identical(unknown$statistical_stages, 2L)
  expect_named(unknown$stages, c("initial", "adaptive"))
  expect_identical(
    vapply(unknown$stages, `[[`, character(1), "profile"),
    c(initial = "unknown_validity", adaptive = "unknown_validity")
  )
  expect_identical(unknown$stages$adaptive$start, "previous_stage")
  expect_identical(
    unknown$stages$adaptive$initial_theta_source,
    "initial_stage"
  )
  expect_true(unknown$stages$adaptive$requires_transition)
})

test_that("stage plans use semantic tuning names while preserving backend values", {
  problem <- make_stage_plan_problem("unknown")
  plan <- HDEL:::.make_misspecification_plan(problem)
  tuning <- HDEL:::.misspecification_stage_tuning(plan$stages$initial)

  expect_identical(tuning$xi_tuning, problem@misspecification@pi)
  expect_identical(tuning$lambda_tuning, problem@misspecification@nu)
  expect_identical(tuning$pi, tuning$xi_tuning)
  expect_identical(tuning$nu, tuning$lambda_tuning)
})
