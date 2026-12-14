test_that("numeric formula lists are portable only without live evaluation", {
  d <- data.frame(y = seq(0, 1, length.out = 20), x = sin(1:20))
  make <- function(env, express = "x * y ~ x * beta") {
    g <- list(stats::as.formula(express, env = env),
              stats::as.formula("y ~ beta", env = env))
    ELproblem(Moment(g = g, data = d), theta0 = c(beta = 0.4),
              method = "PG", tuning = 0.12, tau = 0.05)
  }
  eligible <- function(problem) HDEL:::.hdel_parallel_eligible(problem, formula_lists = TRUE)
  expect_true(eligible(make(baseenv())))
  expect_true(eligible(make(globalenv())))
  live <- new.env(parent = baseenv())
  live[["*"]] <- function(x, y) x + y
  expect_false(eligible(make(live)))
  expect_false(eligible(make(baseenv(), "abs(x) * y ~ x * beta")))
  expect_false(HDEL:::.hdel_parallel_eligible(make(baseenv())))
})

test_that("legacy OPTIM tuning preserves an exact zero and caller RNG", {
  U <- matrix(sin(1:48), 24L, 2L)
  V <- cbind(U, cos(1:24), sin((1:24)/3))
  m <- Moment(model = "linearIV", x = list(U = U, V = V, y = cos((1:24)/2)))
  grid <- TuningGrid("custom", pi = c(0.04, 0.06), nu = 0.12)
  control <- function(w) SolverControl(outer = list(max_iterations = 4L),
                                       parallel = list(workers = w))
  problem <- function(theta0) ELproblem(m, theta0 = theta0,
    method = "OPTIM", tuning = 0.12, tau = 0.04)
  receipt <- function(x) diagnostics(x)$metadata$parallel$single
  set.seed(39667L)
  seed <- .Random.seed
  a <- tune(problem(c(0.1, 0.2)), grid, eligibility = "finite", control = control(1L))
  b <- tune(problem(c(0.1, 0.2)), grid, eligibility = "finite", control = control(2L))
  expect_identical(.Random.seed, seed)
  expect_identical(b@candidates, a@candidates)
  expect_identical(b@selected, a@selected)
  zero <- tune(problem(numeric(2)), grid, eligibility = "finite", control = control(2L))
  expect_identical(receipt(zero)$used_workers, 1L)
  expect_identical(.Random.seed, seed)
  for (fit in zero@fits) expect_equal(unname(fit@theta_draws[, 1L]), numeric(2L))
})

test_that("long MH diagnostics keep identical metrics and caller RNG", {
  set.seed(39671L)
  make <- function() {
    z <- matrix(stats::rnorm(4L * 6000L), 4L)
    rownames(z) <- paste0("b", 1:4)
    new("ELresultMH", theta = rowMeans(z), lambda = 0, theta_draws = z,
        niter = 6000L, method = "MH", status = "completed", converged = TRUE,
        accept_rio = 0.3, diagnostics = list(burn_in = 0L))
  }
  a <- make()
  b <- make()
  seed <- .Random.seed
  ref <- sampling_diagnostics(a, chains = b, parallel = list(workers = 1L))
  tested <- sampling_diagnostics(a, chains = b, parallel = list(workers = 2L))
  expect_identical(.Random.seed, seed)
  expect_identical(tested$parallel$requested_workers, 2L)
  expect_true(tested$parallel$used_workers %in% 1:2)
  ref$parallel <- tested$parallel <- NULL
  expect_identical(tested, ref)
  short <- sampling_diagnostics(a, chains = b, max_lag = 10L)
  expect_identical(short$parallel$used_workers, 1L)
})

test_that("arithmetic formula collections retain the original sampling paths", {
  d <- data.frame(y = cos(1:24) / 3, z = sin(1:24))
  moment <- Moment(g = list(stats::as.formula("y ~ beta", env = baseenv()),
                           stats::as.formula("z * y ~ z * beta", env = baseenv())),
                   data = d)
  ctl <- function(w) SolverControl(sampling = list(mh_iterations = 18L, burn_in = 6L,
    mamis_iterations = 2L, initial_batch_size = 8L, batch_increment = 3L),
    parallel = list(workers = w))
  set.seed(39679L)
  seed <- .Random.seed
  for (method in c("MH", "MAMIS")) {
    problem <- ELproblem(moment, theta0 = c(beta = 0.2), method = method,
                         start_strategy = "user", tuning = 0.12)
    wrapper <- if (method == "MH") mh_chains else mamis_runs
    a <- wrapper(problem, 2L, seeds = c(39683L, 39697L), control = ctl(1L))
    b <- wrapper(problem, 2L, seeds = c(39683L, 39697L), control = ctl(2L))
    expect_identical(parameter_draws(b), parameter_draws(a))
    expect_identical(fit_status(b), fit_status(a))
    expect_identical(.Random.seed, seed)
  }
})

test_that("independent fits do not change the caller's reduction grouping", {
  skip_if_not(HDEL:::.mamis_reference_blas())
  U <- matrix(sin(1:24), 12L, 2L)
  make <- function(r) {
    V <- cbind(U, matrix(cos(seq_len(12L * (r - 2L))), 12L))
    moment <- Moment(model = "linearIV", x = list(U = U, V = V, y = sin(1:12)))
    ELproblem(moment, theta0 = c(0.2, 0.3), method = "PG", tuning = 0.12, tau = 0.05)
  }
  reason <- HDEL:::.hdel_fit_worker_math_reason
  groups <- c(groups = 4L, threshold = 320L)
  old <- options(matprod = "default")
  on.exit(options(old), add = TRUE)
  expect_null(reason(make(159L), groups))
  expect_identical(reason(make(160L), groups), "worker_reduction_order")
  expect_null(reason(make(168L), c(groups = 1L, threshold = 320L)))
  options(matprod = "internal")
  expect_identical(reason(make(8L), groups), "worker_matrix_product_unverified")
})
