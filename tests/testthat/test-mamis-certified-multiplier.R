test_that("the private MAMIS candidate is available in a normal build", {
  n <- 24L
  G <- matrix(c(-.02, .02), n, 12L)
  D <- SolverControl(sampling = list(
    mamis_iterations = 2L, initial_batch_size = 12L, batch_increment = 6L
  ))
  old <- HDEL:::.as_legacy_solver_options(D, list())
  checked <- old
  attr(checked, "hdel_mamis_certified_multiplier") <- TRUE
  fit <- function(o, prior = NULL) {
    set.seed(7337L)
    HDEL:::beta_solver(c(0, 0), function(theta) G, .12, 0, o,
                       prior_conf = prior, method = "MAMIS")
  }
  a <- fit(old)
  b <- fit(checked)
  expect_null(a$diagnostics$candidate_attempted)
  expect_identical(a$status, "completed")
  expect_identical(b$status, "completed")
  expect_identical(b$beta_draws[, 1:12], a$beta_draws[, 1:12])
  expect_equal(b$diagnostics$candidate_accepted, ncol(b$beta_draws))
  expect_true(b$diagnostics$final_inner_kkt_passed)
  expect_equal(sum(b$diagnostics$threshold_guard_restored_points), 0)

  custom <- Prior(density = function(theta) -sum(theta^2), dim = 2, log = TRUE)
  ref <- fit(old, custom)
  fallback <- fit(checked, custom)
  expect_equal(fallback$diagnostics$candidate_attempted, 0)
  expect_true(all(fallback$diagnostics$threshold_guard_stock_round == 1))
  expect_identical(ref$beta_draws, fallback$beta_draws)
  expect_identical(ref$log_weights, fallback$log_weights)
})
