test_that("parallel controls default to automatic worker selection", {
  default <- SolverControl()
  expect_s4_class(default, "SolverControl")
  expect_identical(HDEL:::.control_summary(default)$parallel$workers, "auto")
  expect_identical(
    HDEL:::.control_summary(SolverControl(parallel = list()))$parallel,
    HDEL:::.control_summary(default)$parallel
  )
  expect_identical(
    HDEL:::.control_summary(SolverControl(parallel = list(workers = "auto")))$parallel,
    HDEL:::.control_summary(default)$parallel
  )
})

test_that("serial and integer worker limits coexist with other solver controls", {
  worker_limit <- function(workers) {
    HDEL:::.control_summary(
      SolverControl(parallel = list(workers = workers))
    )$parallel$workers
  }
  expect_identical(worker_limit(1L), 1L)
  expect_identical(worker_limit(2), 2L)
  expect_identical(worker_limit(12L), 12L)

  control <- SolverControl(
    "accurate",
    hmamis = list(scheme = "hard", batch_sizes = c(8L, 13L)),
    parallel = list(workers = 2L)
  )
  expect_s4_class(control, "SolverControl")
  expect_identical(HDEL:::.control_summary(control)$parallel$workers, 2L)
  expect_identical(HDEL:::.hmamis_control(control)$scheme, "hard")
  expect_identical(HDEL:::.hmamis_control(control)$batch_sizes, c(8L, 13L))
  expect_match(paste(capture.output(show(control)), collapse = "\n"), "workers")
  expect_identical(
    HDEL:::.as_legacy_solver_options(control),
    HDEL:::.as_legacy_solver_options(SolverControl("accurate"))
  )
})

test_that("parallel controls reject malformed and ambiguous worker limits", {
  for (workers in list(
    0L, -1L, 1.5, Inf, NaN, NA_integer_, TRUE, "2", "AUTO",
    NULL, numeric(), c(1L, 2L), .Machine$integer.max + 1
  )) {
    expect_error(SolverControl(parallel = list(workers = workers)), "worker")
  }
  expect_error(SolverControl(parallel = "auto"), "parallel")
  expect_error(SolverControl(parallel = list(2L)), "parallel")
  expect_error(SolverControl(parallel = list(threads = 2L)), "parallel|threads")
  expect_error(SolverControl(parallel = list(workers = 2L, workers = 3L)),
               "parallel|worker")
})
