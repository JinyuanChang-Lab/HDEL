independent_fixture <- function(method = "PG", control = SolverControl()) {
  U <- matrix(sin(1:32), 16L, 2L)
  y <- 0.4 * U[, 1L] + cos(1:16) / 3
  V <- cbind(U, matrix(cos(17:48), 16L, 2L))
  ELproblem(Moment(model = "linearIV", x = list(U = U, V = V, y = y)),
            theta0 = c(0.1, 0.2), method = method, tuning = 0.12,
            control = control, start_strategy = "user")
}

test_that("independent maps keep ordered values, conditions and RNG", {
  skip_if_not_installed("processx")
  problem <- independent_fixture()
  task <- function(i) {
    if (i == 2L) warning("second job", call. = FALSE)
    if (i == 3L) return(NULL)
    i * 7L
  }
  environment(task) <- baseenv()
  set.seed(21857L)
  seed <- .Random.seed
  seen <- character()
  result <- withCallingHandlers(
    HDEL:::.hdel_parallel_map(1:4, task, SolverControl(parallel = list(workers = 2L)), problem),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_identical(result$values, list(7L, 14L, NULL, 28L))
  expect_identical(seen, "second job")
  expect_identical(.Random.seed, seed)
  expect_true(result$receipt$used_workers %in% 1:2)
  if (result$receipt$used_workers == 2L) {
    expect_identical(result$receipt$reason, "parallel_completed")
    expect_identical(result$receipt$backend, "processx")
  }
})

test_that("small automatic jobs and live callbacks do not open a pool", {
  calls <- integer()
  task <- function(i) {
    calls <<- c(calls, i)
    i
  }
  run <- HDEL:::.hdel_parallel_map(1:4, task, SolverControl(), independent_fixture())
  expect_identical(calls, 1:4)
  expect_identical(run$receipt$used_workers, 1L)
  callback <- ELproblem(Moment(g = function(theta, x) matrix(x - theta, ncol = 1), x = 1:9),
                        theta0 = 0, method = "PG")
  calls <- integer()
  run <- HDEL:::.hdel_parallel_map(1:4, task, SolverControl(parallel = list(workers = 4L)), callback)
  expect_identical(run$receipt$reason, "callback_not_portable")
  expect_identical(calls, 1:4)
  options_before <- options(warn = 2L)
  on.exit(options(options_before), add = TRUE)
  run <- HDEL:::.hdel_parallel_map(1:4, identity, SolverControl(parallel = list(workers = 4L)),
                                 independent_fixture())
  expect_identical(run$receipt$reason, "caller_execution_required")
})

test_that("independent sampling preserves full draws, run order and RNG", {
  skip_if_not_installed("processx")
  compare <- function(method, wrapper) {
    control <- function(workers) SolverControl(sampling = list(
      mh_iterations = 12L, burn_in = 6L, mamis_iterations = 2L,
      initial_batch_size = 6L, batch_increment = 2L),
      parallel = list(workers = workers))
    base <- independent_fixture(method, control(1L))
    set.seed(28213L)
    seed <- .Random.seed
    a <- suppressWarnings(wrapper(base, 2L, seeds = c(31L, 53L)))
    b <- suppressWarnings(wrapper(base, 2L, seeds = c(31L, 53L), control = control(2L)))
    expect_identical(parameter_draws(b), parameter_draws(a))
    expect_identical(.Random.seed, seed)
    expect_identical(fit_status(b), fit_status(a))
    expect_true(diagnostics(b)$parallel$used_workers %in% 1:2)
  }
  compare("MH", mh_chains)
  compare("MAMIS", mamis_runs)
})

test_that("parallel PG tuning preserves ordered BIC and rejects ignored options", {
  skip_if_not_installed("processx")
  problem <- independent_fixture()
  grid <- TuningGrid("custom", pi = c(0.04, 0.09), nu = 0.12)
  controls <- function(w) SolverControl(outer = list(max_iterations = 12L),
                                         parallel = list(workers = w))
  one <- tune(problem, grid, eligibility = "finite", control = controls(1L))
  two <- tune(problem, grid, eligibility = "finite", control = controls(2L))
  expect_identical(one@candidates, two@candidates)
  expect_identical(one@selected, two@selected)
  expect_true(diagnostics(two)$metadata$parallel$single$used_workers %in% 1:2)
  expect_error(
    tune(problem, grid, eligibility = "finite", control = controls(2L),
         seed = 31L),
    "Unsupported argument.*seed"
  )
})
