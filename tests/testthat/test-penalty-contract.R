test_that("SCAD is the default correctly specified penalty", {
  specification <- Penalty()

  expect_s4_class(specification, "ELPenalty")
  expect_identical(specification@type, "SCAD")
  expect_equal(specification@a, 3.7)
})

test_that("ELproblem penalty can be inspected and replaced", {
  x <- matrix(seq_len(8), ncol = 2)
  moment <- Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
  problem <- ELproblem(moment, theta0 = c(0, 0), method = "PG")

  expect_identical(problem_penalty(problem)@type, "SCAD")
  problem_penalty(problem) <- Penalty("L1")
  expect_identical(problem_penalty(problem)@type, "L1")
})

test_that("multiplier penalty is separate and defaults to L1", {
  x <- matrix(seq_len(8), ncol = 2)
  moment <- Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
  problem <- ELproblem(moment, theta0 = c(0, 0), method = "PG")

  expect_identical(problem_multiplier_penalty(problem)@type, "L1")
  problem_multiplier_penalty(problem) <- Penalty("SCAD")
  expect_identical(problem_multiplier_penalty(problem)@type, "SCAD")
  expect_error(
    ELproblem(
      moment, theta0 = c(0, 0), method = "OPTIM",
      multiplier_penalty = Penalty("SCAD")
    ),
    "available only for method = 'PG'"
  )
})

test_that("L1 and custom penalties have explicit contracts", {
  l1 <- Penalty("L1")
  custom <- Penalty(
    "custom",
    value = function(x, tuning, weight = 1) sum(weight * tuning * abs(x)),
    prox = function(z, step, tuning, weight = 1) {
      sign(z) * pmax(abs(z) - step * tuning * weight, 0)
    },
    zero_kkt = function(gradient, tuning, weight = 1) {
      pmax(abs(gradient) - tuning * weight, 0)
    },
    label = "custom lasso"
  )

  expect_identical(l1@type, "L1")
  expect_identical(custom@label, "custom lasso")
  expect_error(Penalty("custom"), "require")
})

test_that("unsupported penalty-backend combinations fail explicitly", {
  expect_error(
    HDEL:::.validate_legacy_penalty("PG", Penalty("L1")),
    "not yet connected"
  )
  expect_silent(HDEL:::.validate_legacy_penalty("MISSPEC", Penalty("L1")))
  expect_silent(HDEL:::.validate_multiplier_penalty("PG", Penalty("SCAD")))
  expect_error(
    HDEL:::.validate_multiplier_penalty("PG", Penalty(
      "custom",
      value = function(...) 0,
      prox = function(z, ...) z,
      zero_kkt = function(...) 0
    )),
    "Custom multiplier penalties"
  )
})

test_that("legacy solve_lam does not silently replace a SCAD multiplier", {
  x <- matrix(seq_len(8), ncol = 2)
  moment <- Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
  problem <- ELproblem(
    moment, theta0 = c(0, 0), method = "PG",
    multiplier_penalty = Penalty("SCAD")
  )

  expect_error(
    HDEL:::solve_lam(problem),
    "supports only the L1 multiplier penalty"
  )
})
