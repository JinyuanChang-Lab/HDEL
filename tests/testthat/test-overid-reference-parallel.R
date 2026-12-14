overid_reference_fixture <- function(workers) {
  set.seed(42L)
  x <- stats::rnorm(240L, mean = 0.25)
  problem <- ELproblem(
    Moment(g = function(theta, x) {
      residual <- x - theta[1L]
      cbind(mean = residual, variance = residual^2 - 1, skew = residual^3)
    }, x = x),
    theta0 = c(mu = 0.25), method = "PG", tuning = 0.1, parameter_bound = NULL,
    control = SolverControl(parallel = list(workers = workers))
  )
  fit <- methods::new(
    "ELresultOPTIM", theta = c(mu = 0.25), lambda = c(0.01, 0.01, 0),
    method = "PG", niter = 1L, status = "stationarity", converged = TRUE,
    diagnostics = list(full_stationarity_assessed = TRUE), losses = 0
  )
  list(problem = problem, fit = fit)
}

without_reference_receipt <- function(result) {
  result@diagnostics$reference_parallel <- NULL
  result
}

test_that("parallel reference preserves seeded and unseeded public results", {
  serial <- overid_reference_fixture(1L)
  request <- overid_reference_fixture(2L)
  ctl <- overid_control(simulations = 1547L, store_reference = TRUE)
  before <- .Random.seed
  a <- overid_test(serial$fit, serial$problem, seed = 77659L, control = ctl)
  b <- overid_test(request$fit, request$problem, seed = 77659L, control = ctl)
  expect_identical(.Random.seed, before)
  expect_identical(a@status, "completed")
  expect_identical(diagnostics(a)$reference_parallel$reason, "serial_requested")
  expect_true(diagnostics(b)$reference_parallel$used_workers %in% 1:2)
  expect_true(identical(without_reference_receipt(a), without_reference_receipt(b),
                        num.eq = FALSE))
  set.seed(77663L)
  a <- overid_test(serial$fit, serial$problem, control = ctl)
  after <- .Random.seed
  set.seed(77663L)
  b <- overid_test(request$fit, request$problem, control = ctl)
  expect_identical(.Random.seed, after)
  expect_true(identical(without_reference_receipt(a), without_reference_receipt(b),
                        num.eq = FALSE))
})

test_that("small, nested and nondefault-matprod reference paths stay serial", {
  auto <- overid_reference_fixture("auto")
  request <- overid_reference_fixture(2L)
  ctl <- overid_control(simulations = 1547L, store_reference = TRUE)
  result <- overid_test(auto$fit, auto$problem, seed = 77669L, control = ctl)
  expect_identical(diagnostics(result)$reference_parallel$reason,
                   "small_gaussian_reference")
  old <- options("matprod", "HDEL.independent_worker")
  on.exit(options(old), add = TRUE)
  options(HDEL.independent_worker = TRUE)
  result <- overid_test(request$fit, request$problem, seed = 77669L, control = ctl)
  expect_identical(diagnostics(result)$reference_parallel$reason,
                   "nested_workers_disabled")
  options(HDEL.independent_worker = NULL, matprod = "internal")
  result <- overid_test(request$fit, request$problem, seed = 77669L, control = ctl)
  expect_identical(diagnostics(result)$reference_parallel$reason,
                   "reference_matprod_unverified")
  expect_identical(diagnostics(result)$reference_parallel$used_workers, 1L)
})
