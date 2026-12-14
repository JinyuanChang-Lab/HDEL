test_that("the mean shorthand subtracts one parameter per column", {
  X <- matrix(c(1, 4, 2, 7, 3, 9), 3L, 2L,
              dimnames = list(letters[1:3], c("first", "second")))
  theta <- c(first = 0.5, second = -1)
  mean_moment <- Moment(model = "mean", x = list(X = X))
  expected <- sweep(X, 2L, theta, "-")

  expect_s4_class(mean_moment, "Moment")
  expect_identical(mean_moment@moment_fun(theta), expected)
  expect_identical(mean_moment@moment_fun(matrix(theta, ncol = 1L)), expected)
  expect_identical(mean_moment@moment_fun(rev(theta)), sweep(X, 2L, rev(theta), "-"))
  expect_identical(unserialize(serialize(mean_moment, NULL))@moment_fun(theta), expected)
  expect_identical(HDEL:::.fit_fixed_design(mean_moment),
                   HDEL:::.fit_moment_digest(mean_moment@x))
  expect_identical(Moment(model = "mean", x = list(X = X[, 1L, drop = FALSE]))@moment_fun(1),
                   sweep(X[, 1L, drop = FALSE], 2L, 1, "-"))
})

test_that("the mean shorthand validates its own matrix and parameter inputs", {
  X <- matrix(1:6, ncol = 2L)
  expect_error(Moment(model = "mean", x = X), "requires x = list", fixed = TRUE)
  expect_error(Moment(model = "mean", x = list(X = X, ignored = X)), "requires x = list", fixed = TRUE)
  expect_error(Moment(model = "mean", x = list(X = X[1L, , drop = FALSE])), "finite numeric matrix")
  expect_error(Moment(model = "mean", x = list(X = matrix(numeric(), 2L, 0L))), "finite numeric matrix")
  expect_error(Moment(model = "mean", x = list(X = X + NA_real_)), "finite numeric matrix")
  expect_error(Moment(model = "mean", x = list(X = X + 1i)), "finite numeric matrix")
  expect_error(Moment(model = "mean", g = identity, x = list(X = X)), "uses 'model' and 'x'", fixed = TRUE)

  mean_moment <- Moment(model = "mean", x = list(X = X))
  expect_identical(mean_moment@moment_fun(c(0, 0)), X + 0)
  expect_error(mean_moment@moment_fun(0), "one entry per column")
  expect_error(mean_moment@moment_fun(c(0, Inf)), "finite numeric vector")
  expect_error(mean_moment@moment_fun(matrix(c(0, 0), nrow = 1L)), "finite numeric vector")
  expect_error(Moment(model = "poisson", x = list(X = X)), "'model' must be")
  expect_error(Moment(model = "poissonIV", x = list(X = X)), "'model' must be")
})

test_that("the mean shorthand and callback agree on high-dimensional PG and inference", {
  truth <- c(0.45, -0.35, 0.30, numeric(97L))
  for (seed in c(2L, 42L)) {
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
    X <- sweep(matrix(rnorm(50L * 100L, sd = 0.25), 50L), 2L, truth, "+")
    expect_lt(nrow(X), ncol(X))
    models <- list(
      Moment(model = "mean", x = list(X = X)),
      Moment(g = function(theta, x) sweep(x, 2L, theta, "-"), x = X)
    )
    fits <- lapply(models, function(model) {
      problem <- ELproblem(model, parameter_dim = ncol(X), method = "PG",
                           tuning = 0.04, tau = 0.06)
      result <- psolve(problem)
      expect_identical(fit_status(result), "converged")
      expect_identical(diagnose(result)$quality, "strict-certified")
      interval <- infer(result, problem, index = 1:3, zeta = 0.05)
      expect_identical(fit_status(interval), "completed")
      expect_true(all(is.finite(confint(interval))))
      d <- diagnostics(interval)
      expect_true(d$direction_constraint_passed)
      expect_true(d$inner_kkt_passed)
      expect_true(d$outer_stationarity_passed)
      expect_lte(d$outer_stationarity_residual, d$outer_stationarity_threshold)
      list(fit = result, ci = interval)
    })
    expect_identical(coef(fits[[1L]]$fit), coef(fits[[2L]]$fit))
    expect_identical(selected_parameters(fits[[1L]]$fit),
                     selected_parameters(fits[[2L]]$fit))
    expect_identical(confint(fits[[1L]]$ci), confint(fits[[2L]]$ci))
  }
})
