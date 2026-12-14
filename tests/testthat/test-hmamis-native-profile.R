test_that("native profile enclosures contain an analytic optimum", {
  n <- 12L
  U <- matrix(0, n, 2)
  V <- cbind(rep(1, n), rep(c(0.25, -0.25), n / 2))
  model <- HDEL:::.builtin_moment_data("linearIV", list(U = U, V = V, y = rep(1, n)))
  fit <- hmamis_test_reference()$.hmamis_coverage_profile_native(
    model, matrix(0, 2, 3), 0.5, 5L,
    lambda = cbind(c(1, 0), c(0, 0), c(-1, 0))
  )
  target <- n * (log(2) - 0.5)
  expect_identical(fit$certified, c(TRUE, FALSE, FALSE))
  expect_identical(fit$status, c("fenchel_gap", "gap", "primal_domain"))
  expect_lte(fit$lower[1], target)
  expect_gte(fit$upper[1], target)
  expect_lt(fit$gap[1], 1e-8)
  expect_true(all(is.na(fit$logK[-1])))
  expect_equal(fit$receipt$constraint_count, 2)

  candidate <- hmamis_test_reference()$.hmamis_coverage_profile_native(model, matrix(0, 2, 1), 0.5, 1L)
  expect_true(candidate$certified)
  expect_lte(candidate$lower, target)
  expect_gte(candidate$upper, target)
})

test_that("logistic verification uses raw predictors and stays ordered across workers", {
  n <- 16L
  predictor <- c(-80, -5, -0.09, 0, 0.7, 80)
  V <- matrix(1, n, 1)
  U <- cbind(rep(1, n), rep(1, n), rep(1, n))
  model <- HDEL:::.builtin_moment_data("logisticIV",
                                         list(U = U, V = V, y = rep(1, n)))
  draws <- rbind(0, predictor, 0)
  residual <- stats::plogis(-predictor)
  nu <- 0.05
  multiplier <- matrix(ifelse(residual > nu, 1 / nu - 1 / residual, 0), 1)
  target <- n * ifelse(residual > nu, log(residual / nu) - 1 + nu / residual, 0)
  serial <- hmamis_test_reference()$.hmamis_coverage_profile_native(model, draws, nu, 5L, multiplier, workers = 1L)
  expect_true(all(serial$certified))
  expect_true(all(serial$lower <= target & serial$upper >= target))
  expect_identical(serial$plateau, c(rep("outside", 5), "inside"))
  expect_identical(serial$gap[6], 0)
  expect_lt(max(serial$gap), 1e-6)
  for (workers in c(2L, 4L)) {
    team <- hmamis_test_reference()$.hmamis_coverage_profile_native(model, draws, nu, 5L, multiplier,
                                              workers = workers)
    expect_identical(team[names(team) != "receipt"], serial[names(serial) != "receipt"])
    expect_true(team$receipt$worker_count %in% seq_len(workers))
  }
})

test_that("cancellation widens the enclosure and uncertainty is not certified", {
  n <- 10L
  model <- HDEL:::.builtin_moment_data("linearIV", list(
    U = matrix(1, n, 3), V = matrix(1, n, 1), y = rep(1, n)
  ))
  draws <- cbind(c(1e8, 0.001, -1e8), c(1e20, 0.001, -1e20))
  nu <- 0.2
  residual <- 0.999
  witness <- matrix(1 / nu - 1 / residual, 1, 2)
  optimum <- n * (log(residual / nu) - 1 + nu / residual)
  proof <- hmamis_test_reference()$.hmamis_coverage_profile_native(model, draws, nu, 2L, witness)
  expect_true(proof$certified[1])
  expect_lte(proof$lower[1], optimum)
  expect_gte(proof$upper[1], optimum)
  expect_false(proof$certified[2])
  expect_true(is.na(proof$logK[2]))
})
test_that("the native moment certificate encloses the known true-log maximum", {
  G <- matrix(2, 3L, 1L)
  opts <- HDEL:::.as_legacy_solver_options(SolverControl())
  proof <- HDEL:::.hmamis_interval_calculator(3L)(G, 0.5, 0.001, opts)
  optimum <- 3 * (log(4) - .75)
  expect_true(proof$certified)
  expect_lte(proof$lower, optimum)
  expect_gte(proof$upper, optimum)
  expect_lte(proof$gap, .001)
})

test_that("an unverified moment candidate is repaired before supplying a kernel", {
  local_mocked_bindings(hmamis_coverage_candidates_cpp = function(...) {
    list(lambda = matrix(0, 1L, 1L))
  }, .package = "HDEL")
  opts <- HDEL:::.as_legacy_solver_options(SolverControl())
  proof <- HDEL:::.hmamis_interval_calculator(3L)(matrix(2, 3L, 1L), .5, .001, opts)
  expect_true(proof$repaired)
  expect_true(proof$certified)
  expect_lte(proof$gap, .001)
  expect_lt(proof$log_kernel, -1.9)
})
