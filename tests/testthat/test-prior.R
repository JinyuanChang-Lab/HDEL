test_that("Prior expands scalar covariance and validates dimensions", {
  prior <- Prior(mu = c(0, 1), Sigma = 2)

  expect_s4_class(prior, "Prior")
  expect_equal(prior@family, "gaussian")
  expect_equal(prior@Sigma, diag(2, 2))
  expect_error(
    Prior(mu = c(0, 1), Sigma = matrix(c(1, 0, 0, -1), 2, 2)),
    "positive definite",
    fixed = TRUE
  )
})

test_that("Prior accepts a custom density or log-density", {
  prior <- Prior(
    density = function(theta) -sum(abs(theta)),
    dim = 2,
    log = TRUE
  )

  expect_s4_class(prior, "Prior")
  expect_equal(prior@family, "custom")
  expect_equal(HDEL:::prior_dim(prior), 2L)
  expect_true(prior@log_scale)
})

test_that("problem prior accessors avoid constructor name collisions", {
  moment <- Moment(
    g = function(theta, x) x - theta[1],
    x = matrix(1:4)
  )
  problem <- ELproblem(moment, theta0 = 0, prior = Prior(mu = 0))
  expect_s4_class(problem_prior(problem), "Prior")

  problem_prior(problem) <- NULL
  expect_null(problem_prior(problem))
})
