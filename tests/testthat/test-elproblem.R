make_test_moment <- function() {
  x <- matrix(seq_len(8), ncol = 2)
  Moment(
    g = function(theta, x) cbind(x[, 1] - theta[1], x[, 2] - theta[2]),
    x = x
  )
}

test_that("ELproblem records each supported estimation family", {
  moment <- make_test_moment()

  for (method in c("PG", "OPTIM", "MH", "MAMIS")) {
    problem <- ELproblem(moment, theta0 = c(mu1 = 0, mu2 = 0), method = method)
    expect_s4_class(problem, "ELproblem")
    expect_identical(problem@method, method)
  }
})

test_that("ELproblem rejects invalid model inputs", {
  expect_error(
    ELproblem("not-a-moment", theta0 = c(mu = 0)),
    "must be a Moment object",
    fixed = TRUE
  )
})

test_that("user-supplied statistical tuning values are validated", {
  moment <- make_test_moment()
  theta0 <- c(mu1 = 0, mu2 = 0)

  expect_error(
    ELproblem(moment, theta0 = theta0, tuning = c(0.1, 0.2)),
    "finite, non-negative numeric scalar"
  )
  expect_error(
    ELproblem(moment, theta0 = theta0, tau = -0.1),
    "finite, non-negative numeric scalar"
  )
  expect_error(
    ELproblem(moment, theta0 = theta0, tuning = Inf),
    "finite, non-negative numeric scalar"
  )

  problem <- ELproblem(moment, theta0 = theta0, tuning = 0, tau = 0.2)
  expect_identical(problem@tuning, 0)
  expect_identical(problem@tau, 0.2)
})

test_that("correctly specified estimation defaults to PG with SCAD", {
  problem <- ELproblem(make_test_moment(), theta0 = c(mu1 = 0, mu2 = 0))

  expect_identical(problem@method, "PG")
  expect_identical(problem_penalty(problem)@type, "SCAD")
})

test_that("fixed-tuning fits require user-supplied tuning values", {
  problem <- ELproblem(
    make_test_moment(), theta0 = c(mu1 = 0, mu2 = 0), method = "PG"
  )
  expect_false(problem@tuning_explicit)
  expect_false(problem@tau_explicit)
  expect_error(psolve(problem), "Supply a fixed multiplier tuning value")

  explicit <- ELproblem(
    make_test_moment(), theta0 = c(mu1 = 0, mu2 = 0), method = "PG",
    tuning = 0.1, tau = 0.05
  )
  expect_true(explicit@tuning_explicit)
  expect_true(explicit@tau_explicit)
})
