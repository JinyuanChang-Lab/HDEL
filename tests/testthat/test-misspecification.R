make_misspec_test_moment <- function() {
  x <- matrix(seq_len(8), ncol = 2)
  Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
}

test_that("unknown-validity specification stores explicit user tuning", {
  spec <- Misspecification(
    model = "unknown_moment_validity",
    pi = 0.04,
    nu = 0.07,
    tau = 0.12,
    penalize_theta = TRUE
  )

  expect_s4_class(spec, "ELMisspecification")
  expect_identical(spec@model, "unknown_moment_validity")
  expect_identical(spec@pi, 0.04)
  expect_identical(spec@nu, 0.07)
  expect_identical(spec@tau, 0.12)
  expect_length(spec@correct_index, 0L)
  expect_true(spec@penalize_theta)
})

test_that("known-valid-moment specification validates its index set", {
  spec <- Misspecification(
    model = "known_valid_moments",
    pi = 0.04,
    nu = 0.07,
    correct_index = c(3, 1, 2),
    penalize_theta = FALSE
  )

  expect_identical(spec@correct_index, 1:3)
  expect_length(spec@tau, 0L)
  expect_false(spec@penalize_theta)
  expect_error(
    Misspecification("known_valid_moments", 0.04, 0.07),
    "valid_moments"
  )
  expect_error(
    Misspecification("known_valid_moments", 0.04, 0.07,
                     tau = 0.1, correct_index = 1:2),
    "not part"
  )
})

test_that("unified validity interface infers the paper profile", {
  unknown <- Misspecification(
    xi_tuning = 0.04, lambda_tuning = 0.07, validity = "unknown",
    penalize_theta = FALSE
  )
  known <- Misspecification(
    xi_tuning = 0.04, lambda_tuning = 0.07,
    valid_moments = c(3, 1, 2),
    penalize_theta = FALSE
  )

  expect_identical(unknown@model, "unknown_moment_validity")
  expect_identical(unknown@tau, 1)
  expect_length(unknown@correct_index, 0L)
  expect_identical(known@model, "known_valid_moments")
  expect_identical(known@correct_index, 1:3)
  expect_error(
    Misspecification(
      xi_tuning = 0.04, lambda_tuning = 0.07, weight_floor = 0.1,
      valid_moments = 1:2
    ),
    "not part"
  )
  expect_error(
    Misspecification(
      model = "unknown_moment_validity", validity = "known_subset",
      xi_tuning = 0.04, lambda_tuning = 0.07, valid_moments = 1:2
    ),
    "different"
  )
})

test_that("unknown-validity specification rejects known indices and invalid values", {
  expect_error(
    Misspecification("unknown_moment_validity", 0.04, 0.07, 0.1,
                     correct_index = 1:2),
    "must not be supplied"
  )
  expect_error(
    Misspecification("unknown_moment_validity", -0.04, 0.07, 0.1),
    "finite, non-negative"
  )
  expect_identical(
    Misspecification("unknown_moment_validity", 0.04, 0.07)@tau,
    1
  )
  expect_error(
    Misspecification(
      xi_tuning = 0.04, pi = 0.04, lambda_tuning = 0.07
    ),
    "not both"
  )
})

test_that("high-dimensional unknown-validity profile remains explicitly gated", {
  moment <- make_misspec_test_moment()
  unknown <- Misspecification(
    "unknown_moment_validity", pi = 0.04, nu = 0.07, tau = 0.1
  )
  problem <- ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MISSPEC",
    misspecification = unknown
  )

  expect_s4_class(problem@misspecification, "ELMisspecification")
  expect_identical(problem@tuning, unknown@nu)
  expect_identical(problem@tau, unknown@pi)
  adapter <- HDEL:::.profile_adapter("MISSPEC", Penalty(), unknown)
  expect_identical(adapter@model, "unknown_moment_validity")
  expect_identical(
    adapter@stages$initial$multiplier_weighting,
    "max_abs_mean_g_theta_and_tau"
  )
  expect_identical(
    adapter@stages$adaptive$parameter_penalty,
    "reciprocal_weighted_SCAD_on_xi"
  )
  expect_false(adapter@stages$initial$backend_active)
  expect_false(adapter@stages$adaptive$backend_active)
  expect_error(solve(problem), "modified high-dimensional-theta penalty",
               fixed = TRUE)
})

test_that("low-dimensional unknown-validity stages are marked active", {
  unknown <- Misspecification(
    "unknown_moment_validity", pi = 0.04, nu = 0.07, tau = 0.1,
    penalize_theta = FALSE, adaptive_floor = 1e-8
  )
  adapter <- HDEL:::.profile_adapter("MISSPEC", Penalty(), unknown)

  expect_true(adapter@stages$initial$backend_active)
  expect_true(adapter@stages$adaptive$backend_active)
  expect_identical(
    adapter@stages$initial$activation_scope,
    "low_dimensional_theta"
  )
})

test_that("known-valid moments meet the identification-size contract", {
  moment <- make_misspec_test_moment()
  underspecified <- Misspecification(
    "known_valid_moments", pi = 0.04, nu = 0.07,
    correct_index = 1L, penalize_theta = FALSE
  )

  expect_error(
    ELproblem(
      moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MISSPEC",
      misspecification = underspecified
    ),
    "low-dimensional known-valid-moment",
    fixed = TRUE
  )
})

test_that("sparse high-dimensional known validity permits fewer known moments than p", {
  moment <- make_misspec_test_moment()
  high_dimensional <- Misspecification(
    "known_valid_moments", pi = 0.04, nu = 0.07,
    correct_index = 1L, penalize_theta = TRUE
  )

  problem <- ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MISSPEC",
    misspecification = high_dimensional
  )
  expect_s4_class(problem, "ELproblem")
  expect_identical(problem@correct_index, 1L)
})

test_that("known-valid indices cannot exceed the moment dimension", {
  moment <- make_misspec_test_moment()
  invalid_index <- Misspecification(
    "known_valid_moments", pi = 0.04, nu = 0.07,
    correct_index = c(1L, 3L)
  )

  expect_error(
    ELproblem(
      moment, theta0 = c(mu1 = 0, mu2 = 0), method = "MISSPEC",
      misspecification = invalid_index
    ),
    "larger than the moment dimension",
    fixed = TRUE
  )
})

test_that("known-valid and compatibility adapters remain distinct", {
  known <- Misspecification(
    "known_valid_moments", pi = 0.04, nu = 0.07,
    correct_index = 1:2
  )
  explicit <- HDEL:::.profile_adapter("MISSPEC", Penalty(), known)
  legacy <- HDEL:::.profile_adapter("MISSPEC", Penalty())

  expect_identical(explicit@model, "known_valid_moments")
  expect_identical(names(explicit@stages), "estimation")
  expect_true(explicit@stages$estimation$backend_active)
  expect_identical(
    explicit@stages$estimation$multiplier_penalty,
    "SCAD_on_uncertain_multipliers"
  )
  expect_identical(legacy@model, "misspecification_compatibility")
})
