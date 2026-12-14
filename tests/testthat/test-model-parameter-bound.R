bounded_mean <- function(signal, bound = 8, p = 2L) {
  rows <- seq_len(24L)
  noise <- outer(rows, seq_len(p), function(i, j) sin(2 * pi * i * j / 24))
  x <- sweep(noise, 2L, c(signal, rep(0, p - 1L)), "+")
  Moment(g = function(theta, data) {
    stopifnot(all(abs(theta) <= data$bound))
    sweep(data$x, 2L, theta, "-")
  }, x = list(x = x, bound = bound))
}

test_that("the native HMAMIS proposal margin scales with the model box", {
  helpers <- HDEL:::.hmamis_proposal_helpers("soft.R")
  for (B in c(8, 100)) {
    seed <- B * c(-.975, -.5, 0, .5, .975)
    expect_equal(helpers$csj_clip(seed, B), B * c(-.875, -.5, 0, .5, .875))
  }
})

test_that("four methods validate the same explicit model box and refuse conflicting inputs", {
  m <- bounded_mean(0.6)
  for (method in c("PG", "MH", "MAMIS", "HMAMIS")) {
    prior <- if (method == "HMAMIS") Prior(family = "rhs", dim = 2L, s0 = 1L)
    make <- function(theta, bound = 8) ELproblem(m, theta0 = theta, method = method,
      prior = prior, parameter_bound = bound, tuning = .05)
    expect_error(make(c(8, 0)), "strictly inside.*parameter_bound")
    expect_error(make(c(0, 0), Inf), "positive finite scalar")
    problem <- make(c(5, 0))
    expect_identical(HDEL:::.problem_bound(problem), 8)
    expect_error(psolve(problem, theta0 = c(-9, 0),
                        tau = if (method == "PG") 0 else NULL), "strictly inside.*parameter_bound")
  }
  expect_error(ELproblem(m, theta0 = c(0, 0), method = "MH", parameter_bound = 8,
                         control = SolverControl(sampling = list(bounds = c(-4, 4)))),
               "Legacy sampling bounds conflict")
  expect_error(ELproblem(m, theta0 = c(0, 0), method = "HMAMIS", parameter_bound = 8,
                         prior = Prior(family = "rhs", dim = 2L, s0 = 1L, parameter_bound = 4)),
               "RHS prior boundary conflicts")
  expect_null(HDEL:::.problem_bound(ELproblem(m, theta0 = c(0, 0), parameter_bound = NULL)))
})

test_that("PG and all three samplers share the default box and allow overrides", {
  m <- bounded_mean(0.6, bound = 100)
  for (method in c("PG", "MH", "MAMIS", "HMAMIS")) {
    pr <- if (method == "HMAMIS") Prior(family = "rhs", dim = 2L, s0 = 1L)
    problem <- ELproblem(m, theta0 = c(50, 0), method = method, prior = pr, tuning = .05)
    expect_identical(HDEL:::.problem_bound(problem), 100)
    expect_error(ELproblem(m, theta0 = c(100, 0), method = method, prior = pr,
                           tuning = .05), "strictly inside.*parameter_bound = 100")
    custom <- ELproblem(m, theta0 = c(7, 0), method = method, prior = pr,
                        tuning = .05, parameter_bound = 8)
    expect_identical(HDEL:::.problem_bound(custom), 8)
    if (method == "HMAMIS") {
      expect_identical(problem_prior(problem)@parameter_bound, 100)
      expect_identical(problem_prior(custom)@parameter_bound, 8)
      expect_identical(problem_prior(problem)@slab, 1)
      expect_identical(problem_prior(problem)@s0, 1L)
    }
  }
  legacy <- ELproblem(m, theta0 = c(0, 0), method = "HMAMIS", tuning = .05,
                      prior = Prior(family = "rhs", dim = 2L, s0 = 1L, parameter_bound = 4))
  expect_null(HDEL:::.problem_bound(legacy))
  expect_identical(problem_prior(legacy)@parameter_bound, 4)
})

test_that("bounded PG handles an interior, a large, and an active-boundary solution", {
  cases <- rbind(c(.6, .3, .6), c(5.4, 5.1, 5.4), c(8.3, 7.8, 8))
  for (i in seq_len(nrow(cases))) {
    truth <- cases[i, 1L]
    prob <- ELproblem(bounded_mean(truth), theta0 = c(cases[i, 2L], 0),
      start_strategy = "user", parameter_bound = 8, method = "PG", tuning = 0, tau = 0,
      control = SolverControl("accurate"))
    fit <- psolve(prob)
    d <- diagnostics(fit)
    expect_true(all(abs(fit@theta_draws) <= 8))
    expect_lte(abs(coef(fit)[1L] - cases[i, 3L]), 1e-3)
    expect_identical(d$fit_configuration$parameter_bound, 8)
    expect_identical(d$parameter_space, "bounded_box")
    if (i == 3L) {
      expect_true(fit@converged)
      expect_identical(unname(coef(fit)[1L]), 8)
      expect_identical(unname(d$parameter_domain$boundary_coordinates), 1L)
      expect_true(d$outer_stationarity_passed)
      ci <- infer(fit, prob, index = 1L, zeta = .05)
      expect_identical(fit_status(ci), "parameter_boundary_inference_unavailable")
      expect_true(all(is.na(confint(ci))))
    }
  }
})

test_that("bounded MH rejects and bounded MAMIS assigns zero weight outside the common box", {
  m <- bounded_mean(8.15)
  for (method in c("MH", "MAMIS")) {
    prob <- ELproblem(m, theta0 = c(7.85, 0), start_strategy = "user",
      method = method, parameter_bound = 8, tuning = .9,
      prior = Prior(mu = c(7.7, 0), Sigma = diag(c(.2, .2))),
      control = SolverControl(sampling = list(mh_iterations = 50L, burn_in = 5L,
        mh_proposal_scale = .4, mamis_iterations = 2L, initial_batch_size = 45L,
        batch_increment = 5L), parallel = list(workers = 1L)))
    fit <- psolve(prob, seed = 47L)
    d <- diagnostics(fit)
    expect_identical(d$parameter_domain$upper, 8)
    expect_identical(d$parameter_bound, 8)
    expect_gt(d$domain_rejections, 0)
    outside <- colSums(abs(parameter_draws(fit)) > 8) > 0L
    if (method == "MH") {
      expect_false(any(outside))
    } else {
      w <- importance_weights(fit)
      expect_equal(sum(outside), d$domain_rejections)
      expect_true(all(w[outside] == 0))
      expect_equal(sum(w), 1)
    }
  }
})

