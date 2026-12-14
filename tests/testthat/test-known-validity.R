make_known_validity_problem <- function(penalize_theta = FALSE) {
  set.seed(1107)
  n <- 80L
  x <- cbind(
    stats::rnorm(n),
    stats::rnorm(n),
    stats::rnorm(n, mean = 0.7)
  )
  moment <- Moment(
    g = function(theta, x) {
      cbind(
        x[, 1] - theta[1],
        x[, 2] - theta[1],
        x[, 3] - theta[1]
      )
    },
    x = x
  )
  specification <- Misspecification(
    xi_tuning = 0.05,
    lambda_tuning = 0.08,
    valid_moments = 1L,
    penalize_theta = penalize_theta
  )
  ELproblem(
    moment,
    theta0 = c(mu = 0),
    method = "MISSPEC",
    misspecification = specification,
    control = SolverControl(
      outer = list(
        max_iterations = 30L,
        max_inner_evaluations = 120L,
        stationarity_abs_tolerance = 5e-3,
        stationarity_rel_tolerance = 5e-3
      )
    )
  )
}

test_that("known-validity solver uses the shared one-stage SCAD profile", {
  problem <- make_known_validity_problem(FALSE)
  fit <- psolve(problem)

  expect_s4_class(fit, "ELresultMISSPEC")
  expect_identical(fit@known_valid_index, 1L)
  expect_identical(fit@uncertain_index, 2:3)
  expect_identical(fit@xi_index, 2:3)
  expect_setequal(
    c(fit@selected_valid_index, fit@selected_invalid_index),
    1:3
  )
  expect_true(1L %in% fit@selected_valid_index)
  expect_identical(names(fit@stages), "estimation")
  expect_identical(fit@diagnostics$profile_name, "known_valid_moments")
  expect_identical(fit@diagnostics$profile_stage, "estimation")
  expect_identical(fit@diagnostics$multiplier_penalty, "SCAD")
  expect_identical(
    fit@diagnostics$multiplier_solver,
    "SCAD_LLA_with_weighted_IPM"
  )
  expect_identical(fit@diagnostics$statistical_stages, 1L)
  expect_false(fit@diagnostics$two_stage)
  expect_identical(fit@diagnostics$stage_plan$model, "known_valid_moments")
  expect_identical(fit@diagnostics$stage_plan$stages, "estimation")
  expect_identical(
    fit@diagnostics$stage_plan$completed_stages, "estimation"
  )
  expect_true(isTRUE(fit@diagnostics$paper_contract_verified))
})

test_that("known-validity and unknown-validity results share index semantics", {
  problem <- make_known_validity_problem(FALSE)
  fit <- psolve(problem)

  expect_identical(fit@correct_index, fit@selected_valid_index)
  expect_identical(fit@mis_index, fit@selected_invalid_index)
  expect_identical(
    fit@stages$estimation$xi_index,
    fit@uncertain_index
  )
})

test_that("projected intervals reuse the fitted known-valid moment partition", {
  problem <- make_known_validity_problem(FALSE)
  solver_control(problem) <- SolverControl()
  fit <- psolve(problem)
  expect_identical(fit_status(fit), "converged")
  interval <- infer(fit, problem, index = "mu", zeta = 0.2)
  report <- diagnostics(interval)
  expect_identical(fit_status(interval), "completed")
  expect_identical(report$xi_index, fit@xi_index)
  expect_identical(report$known_valid_index, fit@known_valid_index)
  # An independent SE calculation from the adjusted observations.
  center <- unname(rowMeans(confint(interval)))
  adjusted <- problem@moment@moment_fun(center)
  adjusted[, fit@xi_index] <- sweep(
    adjusted[, fit@xi_index, drop = FALSE], 2L, as.numeric(fit@xi), "-"
  )
  projected <- drop(adjusted %*% report$transformation)
  slope <- abs(sum(report$transformation))
  oracle_se <- sqrt(mean(projected^2)) / (slope * sqrt(nrow(adjusted)))
  expect_equal(unname(report$standard_error), oracle_se, tolerance = 1e-8)
})

test_that("known-validity tuning plans use the one-stage SCAD rate convention", {
  problem <- make_known_validity_problem(FALSE)
  plan <- tuning_plan(problem, TuningGrid(rule = "B", npoints = 2L))

  expect_named(plan, "single")
  expect_equal(nrow(plan$single), 4L)
  expect_identical(unique(plan$single$stage), "single")
  expect_identical(unique(plan$single$rate_stage), "adaptive")
  expect_equal(unique(plan$single$pi_exponent), 0.4)
  expect_equal(unique(plan$single$nu_exponent), 0.4)
})

test_that("known-validity BIC follows the paper EL-ratio criterion", {
  problem <- make_known_validity_problem(FALSE)
  original_specification <- problem@misspecification
  selection <- tune(
    problem,
    TuningGrid(
      "custom",
      xi_tuning = c(0.04, 0.06),
      lambda_tuning = 0.08
    ),
    eligibility = "finite"
  )

  expect_s4_class(selection, "ELTuningResult")
  expect_equal(nrow(selection@candidates), 2L)
  expect_true(all(is.finite(selection@candidates$BIC)))
  expect_true(all(selection@candidates$domain_valid))
  expect_true(all(selection@candidates$numerically_admissible))
  expect_identical(
    selection@metadata$bic_contract,
    "PEL_EL_ratio_plus_log_n_df_psi"
  )
  expect_false(selection@metadata$bic_counts_multiplier)
  expect_identical(problem@misspecification, original_specification)

  for (index in seq_along(selection@fits)) {
    fit <- selection@fits[[index]]
    moments <- problem@moment@moment_fun(fit@theta)
    adjusted <- moments
    adjusted[, fit@xi_index] <- sweep(
      moments[, fit@xi_index, drop = FALSE], 2L, fit@xi, "-"
    )
    predictor <- 1 + drop(adjusted %*% fit@lambda)
    df_psi <- sum(abs(c(fit@theta, fit@xi)) > 1e-6)
    expected <- 2 * sum(log(predictor)) + log(nrow(adjusted)) * df_psi

    expect_equal(selection@candidates$BIC[index], expected,
                 tolerance = 1e-10)
    expect_identical(selection@candidates$df_criterion[index],
                     as.integer(df_psi))
  }
  expect_s4_class(selected_fit(selection), "ELresultMISSPEC")
  selected <- selected_fit(selection)
  conf <- diagnostics(selected)$fit_configuration
  expect_equal(conf$lambda_tuning, selection@candidates$lambda_tuning[selection@selected])
  expect_equal(conf$xi_tuning, selection@candidates$xi_tuning[selection@selected])
  expect_identical(conf$known_valid_index, selected@known_valid_index)
  expect_identical(conf$xi_index, selected@xi_index)
  expect_identical(conf$multiplier_penalty$type, "SCAD")
})

test_that("structural inner failures cannot receive a finite known-validity BIC", {
  problem <- make_known_validity_problem(FALSE)
  fit <- psolve(problem)
  fit@diagnostics$inner_unbounded <- TRUE
  fit@diagnostics$inner_solver_converged <- FALSE
  fit@diagnostics$inner_kkt_passed <- FALSE
  bic <- HDEL:::.known_validity_bic(fit, problem, 1e-6)

  expect_identical(bic$value, Inf)
  expect_false(bic$numerically_admissible)
})

test_that("compiled high-dimensional profile accepts fewer known moments than p", {
  set.seed(8312)
  n <- 50L
  x <- matrix(stats::rnorm(n * 4L), nrow = n)
  moment <- Moment(
    g = function(theta, x) {
      cbind(
        x[, 1L] - theta[1L],
        x[, 2L] - theta[2L],
        x[, 3L] - theta[1L],
        x[, 4L] - theta[2L]
      )
    },
    x = x
  )
  problem <- ELproblem(
    moment,
    theta0 = c(theta1 = mean(x[, 1L]), theta2 = 0),
    method = "MISSPEC",
    misspecification = Misspecification(
      xi_tuning = 0.05,
      lambda_tuning = 0.10,
      valid_moments = 1L,
      penalize_theta = TRUE
    ),
    control = SolverControl(outer = list(
      max_iterations = 1L,
      max_inner_evaluations = 20L
    ))
  )

  fit <- psolve(problem)
  expect_s4_class(fit, "ELresultMISSPEC")
  expect_identical(fit@known_valid_index, 1L)
  expect_identical(fit@uncertain_index, 2:4)
})

test_that("known-validity tuning rejects a two-stage transition option", {
  problem <- make_known_validity_problem(FALSE)
  expect_error(
    tune(
      problem,
      TuningGrid("custom", xi_tuning = 0.04, lambda_tuning = 0.08),
      stage_transition = "approximate"
    ),
    "used only by the unknown-moment-validity"
  )
})
