make_tuning_test_problem <- function(method = "PG", misspecification = NULL) {
  x <- matrix(seq_len(24), nrow = 12, ncol = 2)
  moment <- Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
  ELproblem(
    moment,
    theta0 = c(mu1 = 0, mu2 = 0),
    method = method,
    tuning = 0.1,
    tau = 0.05,
    misspecification = misspecification
  )
}

test_that("B rule resolves the documented two-stage orders", {
  grid <- TuningGrid()
  initial <- tuning_values(grid, n = 100, r = 120, stage = "initial")
  adaptive <- tuning_values(grid, n = 100, r = 120, stage = "adaptive")

  expect_s4_class(grid, "ELTuningGrid")
  expect_identical(grid@rule, "B")
  expect_equal(nrow(initial), 100L)
  expect_equal(unique(initial$pi_factor), 1)
  expect_equal(unique(initial$nu_factor), 1.25)
  expect_equal(unique(initial$pi_exponent), 0.6)
  expect_equal(unique(adaptive$pi_exponent), 0.4)
  expect_equal(
    initial$pi[1], 0.02 * (log(120) / 100)^0.6,
    tolerance = 1e-14
  )
  expect_equal(
    adaptive$pi[1], 0.02 * (log(120) / 100)^0.4,
    tolerance = 1e-14
  )
})

test_that("B rule changes finite-sample coefficients without changing rates", {
  low <- tuning_values(TuningGrid(), n = 100, r = 50, stage = "initial")
  high <- tuning_values(TuningGrid(), n = 100, r = 120, stage = "initial")

  expect_equal(unique(low$pi_factor), 4)
  expect_equal(min(low$pi_coefficient), 0.08)
  expect_equal(max(low$pi_coefficient), 0.80)
  expect_equal(min(high$pi_coefficient), 0.02)
  expect_equal(max(high$pi_coefficient), 0.20)
  expect_equal(unique(low$pi_exponent), unique(high$pi_exponent))
})

test_that("user ranges and complete Cartesian grids are retained", {
  grid <- TuningGrid(
    rule = "B", xi_range = c(0.01, 0.10),
    lambda_range = c(0.03, 0.30), npoints = c(4, 5)
  )
  values <- tuning_values(grid, n = 100, r = 120, stage = "adaptive")

  expect_equal(nrow(values), 20L)
  expect_equal(length(unique(values$pi)), 4L)
  expect_equal(length(unique(values$nu)), 5L)
  expect_equal(values$xi_tuning, values$pi)
  expect_equal(values$lambda_tuning, values$nu)
  expect_equal(range(values$pi_coefficient), c(0.01, 0.10))
  expect_equal(range(values$nu_coefficient), c(0.0375, 0.375))
})

test_that("custom absolute grids support one-stage fitting plans", {
  grid <- TuningGrid(
    "custom",
    xi_tuning = c(0.01, 0.02),
    lambda_tuning = c(0.1, 0.2, 0.3)
  )
  plan <- tuning_plan(make_tuning_test_problem(), grid)

  named_grid <- TuningGrid(tau = c(0.01, 0.02), tuning = c(0.1, 0.2, 0.3))
  expect_identical(named_grid, grid)
  expect_identical(plan$single$tau, plan$single$pi)
  expect_identical(plan$single$tuning, plan$single$nu)
  expect_output(show(named_grid), "2 x 3")

  expect_named(plan, "single")
  expect_equal(nrow(plan$single), 6L)
  expect_equal(sort(unique(plan$single$pi)), c(0.01, 0.02))
  expect_equal(sort(unique(plan$single$nu)), c(0.1, 0.2, 0.3))
  expect_error(
    tuning_values(TuningGrid(), 100, 120, "single"),
    "defined only for the initial and adaptive"
  )
})

test_that("grid aliases identify conflicts and missing axes", {
  expect_error(TuningGrid(tau = 0.1, xi_tuning = 0.2, tuning = 0.3), "xi_tuning.*tau")
  expect_error(TuningGrid("custom", tau = 0.1, pi = 0.1, nu = 0.2), "pi.*tau")
  expect_error(TuningGrid(tau = 0.1, tuning = 0.2, lambda_tuning = 0.3),
               "lambda_tuning.*tuning")
  expect_error(TuningGrid(tau = 0.1), "both 'tau' and 'tuning'")
  expect_error(TuningGrid("B", tau = 0.1, tuning = 0.2), "custom")
  expect_error(tuning_plan(make_tuning_test_problem()), "TuningGrid\\(tau")
})

test_that("unknown validity creates a two-stage B tuning plan", {
  misspecification <- Misspecification(
    "unknown_moment_validity", pi = 0.05, nu = 0.1, tau = 1,
    penalize_theta = FALSE
  )
  problem <- make_tuning_test_problem("MISSPEC", misspecification)
  plan <- tuning_plan(problem, TuningGrid(npoints = 3))

  expect_named(plan, c("initial", "adaptive"))
  expect_equal(nrow(plan$initial), 9L)
  expect_equal(nrow(plan$adaptive), 9L)
  expect_equal(unique(plan$initial$pi_exponent), 0.6)
  expect_equal(unique(plan$adaptive$pi_exponent), 0.4)
})

test_that("tuning selection records certified and unfiltered minima", {
  candidates <- data.frame(
    BIC = c(1, 0.5, 0.5),
    certified = c(TRUE, FALSE, TRUE),
    quality = c(
      "strict-certified", "balanced-approximate", "strict-certified"
    ),
    df_parameter = c(2, 1, 1),
    df_multiplier = c(2, 1, 1),
    pi = c(0.1, 0.2, 0.3),
    nu = c(0.1, 0.2, 0.3)
  )
  certified <- HDEL:::.select_tuning_index(
    candidates, "certified", "sparser", 1e-8
  )
  finite <- HDEL:::.select_tuning_index(
    candidates, "finite", "sparser", 1e-8
  )
  approximate <- HDEL:::.select_tuning_index(
    candidates, "approximate", "first", 1e-8
  )

  expect_identical(certified$selected, 3L)
  expect_identical(finite$selected, 3L)
  expect_equal(finite$ties, c(2L, 3L))
  expect_identical(approximate$selected, 2L)
})

test_that("paper-specific criterion degrees of freedom control tie breaking", {
  candidates <- data.frame(
    BIC = c(0.5, 0.5),
    certified = c(TRUE, TRUE),
    quality = c("strict-certified", "strict-certified"),
    df_criterion = c(2, 1),
    df_parameter = c(2, 1),
    df_multiplier = c(0, 20),
    pi = c(0.1, 0.2),
    nu = c(0.1, 0.2)
  )
  selected <- HDEL:::.select_tuning_index(
    candidates, "certified", "sparser", 1e-8
  )

  expect_identical(selected$selected, 2L)
})

test_that("one-stage tuning selection fits a custom fixed grid", {
  set.seed(12001)
  x <- matrix(stats::rnorm(40), nrow = 20, ncol = 2)
  moment <- Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
  problem <- ELproblem(
    moment, theta0 = c(mu1 = 0, mu2 = 0), method = "PG",
    tuning = 0.1, tau = 0.02
  )
  result <- tune(
    problem,
    TuningGrid("custom", pi = 0.02, nu = 0.1),
    eligibility = "finite",
    control = SolverControl(outer = list(
      max_iterations = 2L,
      max_inner_evaluations = 50L
    ))
  )

  expect_s4_class(result, "ELTuningResult")
  expect_equal(nrow(result@candidates), 1L)
  expect_true(is.finite(result@candidates$BIC))
  expect_identical(result@selected, 1L)
  expect_s4_class(selected_fit(result), "ELresultOPTIM")
  expect_equal(result@candidates$tau, 0.02)
  expect_equal(result@candidates$tuning, 0.1)
  expect_output(show(result), "tau = 0.02, tuning = 0.1")
})
