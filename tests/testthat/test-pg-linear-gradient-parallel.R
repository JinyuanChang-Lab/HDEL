pg_parallel_fixture <- function() {
  set.seed(48013L)
  n <- 65L
  p <- 260L
  U <- matrix(rnorm(n * p, sd = 0.8), n, p)
  V <- cbind(U, matrix(rnorm(n * 60L, sd = 0.46), n, 60L))
  y <- drop(U[, 1:3] %*% c(0.57, -0.44, 0.31)) + rnorm(n, sd = 0.26)
  list(U = U, V = V, y = y)
}

pg_parallel_control <- function(workers, iterations = 24L) {
  SolverControl(outer = list(max_iterations = iterations,
                            max_inner_evaluations = 60L),
                parallel = list(workers = workers))
}

pg_parallel_problem <- function(data, moment = Moment(model = "linearIV", x = data)) {
  ELproblem(moment, theta0 = numeric(ncol(data$U)), tuning = 0.10, tau = 0.025,
            method = "PG", start_strategy = "user")
}

pg_parallel_signature <- function(value) {
  d <- value@diagnostics
  d$pg_linear_gradient_execution <- NULL
  d$control$parallel <- NULL
  d$start <- d$start[!grepl("elapsed", names(d$start), fixed = TRUE)]
  value@diagnostics <- d
  value
}

test_that("PG threads preserve the complete profiled fit", {
  data <- pg_parallel_fixture()
  problem <- pg_parallel_problem(data)
  seed <- .Random.seed
  old <- psolve(problem, control = pg_parallel_control(1L))
  threaded <- psolve(problem, control = pg_parallel_control(2L))
  expect_identical(.Random.seed, seed)
  expect_true(identical(pg_parallel_signature(threaded), pg_parallel_signature(old),
                        num.eq = FALSE, single.NA = FALSE))
  info <- diagnostics(threaded)$pg_linear_gradient_execution
  expect_true(info$used_workers %in% 1:2)
  if (info$used_workers == 2L) {
    expect_true(info$bitwise_preflight_passed)
    expect_gt(info$parallel_gradients, 1)
    expect_identical(info$backend, "openmp")
  } else {
    expect_identical(info$backend, "serial")
  }
  planned <- HDEL:::.pg_linear_gradient_plan(
    pg_parallel_control("auto"), problem, "L1", list(max_iter = 24L),
    FALSE, FALSE
  )
  expect_identical(planned$reason, "small_gradient_workload")
  expect_identical(planned$planned_workers, 1L)
})

test_that("PG preflight uses the old full gradient if it differs", {
  data <- pg_parallel_fixture()
  method <- "PG"
  starting <- numeric(ncol(data$U))
  moment <- Moment(model = "linearIV", x = data)
  opt <- HDEL:::.as_legacy_solver_options(pg_parallel_control(2L, 2L), list())
  base <- HDEL:::beta_solver(starting, moment@moment_fun, 0.10, 0.025, opt,
                              method = method)
  attr(opt, "hdel_pg_linear_gradient") <- list(
    U = data$U, V = data$V * 0, y = data$y, workers = 2L
  )
  variant <- HDEL:::beta_solver(starting, moment@moment_fun, 0.10, 0.025, opt,
                                 method = method)
  trace <- variant$diagnostics$pg_linear_gradient_native
  expect_false(trace$bitwise_preflight_passed)
  expect_identical(trace$used_workers, 1L)
  expect_true(trace$reason %in% c("bitwise_preflight_mismatch", "team_unavailable",
                                  "native_blas_unavailable"))
  variant$diagnostics$pg_linear_gradient_native <- NULL
  expect_true(identical(variant, base, num.eq = FALSE, single.NA = FALSE))
})

test_that("PG avoids unsupported callbacks and nested tune teams", {
  data <- pg_parallel_fixture()
  moment <- Moment(g = function(theta, data) data$V * (data$y - drop(data$U %*% theta)),
                   x = data)
  arbitrary <- pg_parallel_problem(data, moment)
  ctl <- pg_parallel_control(2L, 1L)
  skip <- HDEL:::.pg_linear_gradient_plan(
    ctl, arbitrary, "L1", list(max_iter = 24L), FALSE, FALSE
  )
  expect_identical(skip$reason, "unsupported_moment")
  structured <- pg_parallel_problem(data)
  logged_moment <- structured@moment@moment_fun
  debug(logged_moment)
  instrumented <- HDEL:::.pg_linear_gradient_plan(
    ctl, structured, "L1", list(max_iter = 24L), FALSE, FALSE
  )
  undebug(logged_moment)
  expect_identical(instrumented$reason, "instrumented_moment")
  unsupported <- HDEL:::.pg_linear_gradient_plan(
    ctl, structured, "SCAD", list(max_iter = 24L), FALSE, FALSE
  )
  expect_identical(unsupported$reason, "unsupported_multiplier_penalty")
  small_U <- data$U[, 1:3]
  smaller <- pg_parallel_problem(list(U = small_U, V = data$V[, 1:6], y = data$y))
  result <- tune(smaller, TuningGrid("custom", pi = c(0.025, 0.035), nu = 0.10),
                 eligibility = "finite", control = ctl)
  receipts <- lapply(result@fits, function(x) diagnostics(x)$pg_linear_gradient_execution)
  expect_length(receipts, 2L)
  for (info in receipts) {
    expect_identical(info$used_workers, 1L)
    expect_identical(info$reason, "outer_collection")
  }
})
