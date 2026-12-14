test_that("function moments preserve observation and moment dimensions", {
  x <- matrix(seq_len(12), ncol = 2)
  g <- function(theta, x) {
    cbind(x[, 1] - theta[1], x[, 2] - theta[2])
  }

  moment <- Moment(g = g, x = x)
  value <- moment@moment_fun(c(mu1 = 0, mu2 = 0))

  expect_s4_class(moment, "Moment")
  expect_equal(dim(value), c(nrow(x), 2L))
  expect_true(all(is.finite(value)))
})

test_that("formula moments construct a valid moment matrix", {
  dat <- data.frame(y = 1:5, x = 2:6)
  moment <- Moment(g = y ~ x - 1, data = dat)
  value <- moment@moment_fun(c(x = 1))

  expect_equal(dim(value), c(nrow(dat), 1L))
})

test_that("regression and instruments share observations and account for offsets", {
  dat <- data.frame(y = c(3, NA, 7, 9), d = 1:4,
                    z = c(2, 3, NA, 5), o = c(1, 2, 3, 4))
  moment <- Moment(g = y ~ 0 + d + offset(o), x = ~ 0 + z, data = dat)
  expect_equal(as.numeric(moment@moment_fun(c(d = 0))), c(4, 25))
  expect_equal(as.numeric(moment@moment_fun(c(d = 1))), c(2, 5))
  expect_equal(as.numeric(Moment(g = y ~ 0 + d + offset(o), data = dat)@moment_fun(1)),
               c(1, 3, 4))
  empty <- transform(dat, z = c(NA, 3, NA, NA))
  expect_error(Moment(g = y ~ d, x = ~ z, data = empty), "No complete observations")

  full <- Moment(g = y ~ d + offset(o), x = ~ 0 + z, data = dat)
  theta <- c(d = 1, "(Intercept)" = .5)
  expect_equal(as.numeric(full@moment_fun(theta)), c(1, 2.5))
  problem <- ELproblem(full, theta0 = theta, tuning = .1)
  expect_equal(as.numeric(HDEL:::.problem_moment_fun(problem)(unname(theta))), c(1, 2.5))
})

test_that("formula-list moments preserve observation-by-equation ordering", {
  dat <- data.frame(x = 1:3, x2 = c(1, 4, 9))
  moment <- Moment(
    g = list(x ~ mu, x2 ~ mu^2 + sig),
    data = dat
  )

  value <- moment@moment_fun(c(mu = 1, sig = 1))
  expected <- cbind(dat$x - 1, dat$x2 - 2)

  expect_equal(dim(value), c(3L, 2L))
  expect_equal(unname(value), unname(expected))
})

test_that("formula-list moments support compound left sides and zero right sides", {
  dat <- data.frame(
    y = c(2, 4, 6),
    d = c(1, 2, 3),
    z = c(1, -1, 2)
  )
  moment <- Moment(g = list(z * (y - d * beta) ~ 0), data = dat)

  value <- moment@moment_fun(c(beta = 1.5))
  expected <- matrix(dat$z * (dat$y - dat$d * 1.5), ncol = 1L)

  expect_equal(dim(value), c(3L, 1L))
  expect_equal(unname(value), unname(expected))
})

test_that("formula-list moments retain matrix dimensions in singleton cases", {
  one_observation <- data.frame(x = 2, y = 5)
  two_equations <- Moment(
    g = list(x ~ mu, y ~ mu + delta),
    data = one_observation
  )
  one_equation <- Moment(g = list(x ~ mu), data = data.frame(x = 1:3))

  expect_equal(dim(two_equations@moment_fun(c(mu = 1, delta = 2))), c(1L, 2L))
  expect_equal(dim(one_equation@moment_fun(c(mu = 1))), c(3L, 1L))
})

test_that("formula-list moments validate parameter length and names", {
  moment <- Moment(g = list(x ~ mu, y ~ mu + sig), data = data.frame(x = 1:3, y = 2:4))

  expect_error(
    moment@moment_fun(c(mu = 1)),
    "length of 'theta'"
  )
  expect_error(
    moment@moment_fun(c(mu = 1, wrong = 2)),
    "must contain each parameter"
  )
  expect_error(Moment(g = list(~ mu), data = data.frame(x = 1:3)),
               "two-sided formula")
  expect_error(ELproblem(moment, parameter_names = c("mu", "wrong"), tuning = .1),
               "each inferred parameter")
  expect_identical(names(ELproblem(moment, parameter_dim = 2L, tuning = .1)@theta0),
                   c("mu", "sig"))
})

test_that("formula-list fitting preserves the ELproblem parameter order", {
  set.seed(461L)
  dat <- data.frame(x1 = rnorm(50L, .8, .25), x2 = rnorm(50L, -.35, .25))
  moment <- Moment(g = list(x1 ~ a, x2 ~ b), data = dat)
  theta <- setNames(colMeans(dat), c("a", "b"))
  problem <- ELproblem(moment, theta0 = theta, parameter_names = c("b", "a"),
                       start_strategy = "user", tuning = .1, tau = .01)
  expect_identical(problem@theta0, theta[c("b", "a")])
  fit <- psolve(problem, theta0 = theta)
  expect_identical(fit_status(fit), "converged")
  expect_equal(coef(fit), theta[c("b", "a")], tolerance = 1e-6)
  expect_equal(colMeans(moment@moment_fun(coef(fit))), c(0, 0), tolerance = 1e-6)
  initial <- HDEL:::.sampling_initial_values(problem, 2L, list(theta, rev(theta)))
  expect_equal(unname(initial), matrix(theta[c("b", "a")], 2L, 2L))
  old_fit <- fit
  old_fit@diagnostics$fit_configuration$version <- 1L
  expect_error(HDEL:::.check_fit_configuration(old_fit, problem, "infer"),
               "different parameter order")
})

test_that("three linear IV moment specifications are numerically identical", {
  set.seed(1729)
  n <- 12
  p <- 3
  r <- 4
  D <- matrix(rnorm(n * p), n, p)
  Z <- matrix(rnorm(n * r), n, r)
  theta <- c(theta1 = 0.4, theta2 = -0.2, theta3 = 0.1)
  y <- drop(D %*% theta) + rnorm(n, sd = 0.1)
  dat <- data.frame(y = y, D, Z, check.names = FALSE)
  names(dat) <- c("y", paste0("d", seq_len(p)), paste0("z", seq_len(r)))

  function_moment <- Moment(
    g = function(theta, x) {
      residual <- x$y - drop(x$D %*% theta)
      residual * x$Z
    },
    x = list(y = y, D = D, Z = Z)
  )
  formula_moment <- Moment(
    g = y ~ d1 + d2 + d3 - 1,
    x = ~ z1 + z2 + z3 + z4 - 1,
    data = dat
  )
  equation_list <- lapply(seq_len(r), function(j) {
    as.formula(sprintf(
      "z%d * (y - d1 * theta1 - d2 * theta2 - d3 * theta3) ~ 0",
      j
    ))
  })
  list_moment <- Moment(g = equation_list, data = dat)

  for (candidate in list(theta, theta + c(0.1, -0.1, 0.05), theta * 0)) {
    expected <- function_moment@moment_fun(candidate)
    formula_value <- formula_moment@moment_fun(unname(candidate))
    list_value <- list_moment@moment_fun(candidate)

    expect_equal(dim(formula_value), dim(expected))
    expect_equal(dim(list_value), dim(expected))
    expect_equal(as.numeric(formula_value), as.numeric(expected), tolerance = 1e-12)
    expect_equal(as.numeric(list_value), as.numeric(expected), tolerance = 1e-12)
  }
})
