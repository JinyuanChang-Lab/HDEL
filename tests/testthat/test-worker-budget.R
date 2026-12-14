test_that("the shared planner preserves legacy caps and guards density nesting", {
  run <- function() {
    keys <- c("SLURM_CPUS_PER_TASK", "PBS_NP", "_R_CHECK_LIMIT_CORES_")
    saved <- Sys.getenv(keys, unset = NA_character_)
    opt <- options(HDEL.independent_worker = FALSE)
    on.exit({
      Sys.unsetenv(keys)
      if (any(!is.na(saved))) do.call(Sys.setenv, as.list(saved[!is.na(saved)]))
      options(opt)
    })
    Sys.unsetenv(keys)
    plan <- HDEL:::.hdel_parallel_plan
    setting <- list(workers = 8L)
    expect_identical(plan(setting, 50L, FALSE, "small")$planned_workers, 4L)
    big <- function(s = setting, jobs = 50L, small = FALSE) {
      plan(s, jobs, small, "small", backend_limit = 32L, available = 12L,
           guard_nested = TRUE, report_limit = TRUE)
    }
    expect_identical(big()$planned_workers, 8L)
    expect_identical(big(list(workers = "auto"))$planned_workers, 12L)
    expect_identical(big(list(workers = "auto"), small = TRUE)$reason, "small")
    expect_identical(big(list(workers = 1L))$reason, "serial_requested")
    expect_identical(big(jobs = 3L)$reason, "job_limit")
    Sys.setenv(PBS_NP = "3", SLURM_CPUS_PER_TASK = "6")
    expect_identical(big()$planned_workers, 3L)
    expect_identical(big()$reason, "scheduler_limit")
    Sys.setenv("_R_CHECK_LIMIT_CORES_" = "true")
    expect_identical(big()$reason, "package_check_limit")
    options(HDEL.independent_worker = TRUE)
    expect_identical(big()$planned_workers, 1L)
    expect_identical(big()$reason, "nested_workers_disabled")
  }
  run()
})
