stationarity_inference_fixture <- function() {
  set.seed(42)
  x <- stats::rnorm(240, mean = 0.25)
  g <- function(theta, x) {
    e <- x - theta[1L]
    cbind(e, e^2 - 1, e^3)
  }
  problem <- ELproblem(Moment(g = g, x = x), theta0 = c(mu = 0.25),
                       method = "PG", tuning = 0.1, parameter_bound = NULL)
  fit <- methods::new("ELresultOPTIM", theta = c(mu = 0.25),
    lambda = c(0.01, 0.01, 0), method = "PG", niter = 1L,
    status = "converged", converged = TRUE,
    diagnostics = list(full_stationarity_assessed = TRUE), losses = 0)
  list(problem = problem, fit = fit)
}

test_that("tiny profile steps do not masquerade as convergence", {
  set.seed(42)
  x <- stats::rnorm(240, mean = 0.25)
  g <- function(theta) {
    e <- x - theta[1L]
    cbind(e, e^2 - 1, e^3)
  }
  result <- HDEL:::inference_bridge(
    theta_hat = 0.25, g_fun = g, index = 1L,
    xi = numeric(0), correct_idx = integer(0), zeta = 0.1,
    quantile = 0.05,
    opt_list = list(
      max_iter = 5L, pg_initial_step = 1e-12, pg_min_step = 1e-12,
      learning_rate = 1e-12
    ),
    ecos_control = ECOSolveR::ecos.control(), verbose = FALSE
  )
  expect_false(result$converged)
  expect_false(result$diagnostics$outer_stationarity_passed)
  expect_gt(result$diagnostics$outer_stationarity_residual, 1)
  expect_true(all(is.nan(result$ci)))
})

test_that("inference rejects nonfinite alpha and noninteger or duplicate indices", {
  fixture <- stationarity_inference_fixture()
  expect_error(infer(fixture$fit, fixture$problem, zeta = 0.1, alpha = NA_real_),
               "alpha")
  expect_error(infer(fixture$fit, fixture$problem, zeta = 0.1, index = 1.5),
               "integer parameter positions")
  expect_error(infer(fixture$fit, fixture$problem, zeta = 0.1, index = c(1, 1)),
               "duplicates")
})

test_that("inference profile center has an independent analytic stationarity check", {
  fixture <- stationarity_inference_fixture()
  result <- infer(fixture$fit, fixture$problem, zeta = 0.1)
  expect_true(result@diagnostics$converged)
  parameter <- as.numeric(result@diagnostics$profile_parameter)
  A <- result@diagnostics$transformation
  x <- fixture$problem@moment@x
  e <- x - parameter
  G <- cbind(e, e^2 - 1, e^3) %*% A
  inner <- HDEL:::lam_solve(parameter,
    function(theta) fixture$problem@moment@moment_fun(theta) %*% A,
    nu = 0, opt_list = list(), verbose = FALSE)
  derivative <- cbind(-1, -2 * e, -3 * e^2) %*% A
  score <- sum(drop(derivative) * inner$lambda[1L] /
                 (1 + drop(G %*% inner$lambda)))
  expect_true(inner$kkt_passed)
  expect_lte(abs(score), result@diagnostics$outer_stationarity_threshold * 1.05)
})

test_that("projected intervals use the refitted nonlinear derivative and center", {
  x <- seq(0.2, 3, length.out = 100L)
  problem <- ELproblem(Moment(g = function(theta, x) {
    cbind(x - theta[1L]^2)
  }, x = x), theta0 = c(scale = 1.05), method = "PG", tuning = 0.1, parameter_bound = NULL)
  fit <- methods::new(
    "ELresultOPTIM", theta = c(scale = 1.05), lambda = 0,
    method = "PG", niter = 1L, status = "converged", converged = TRUE,
    losses = 0
  )
  interval <- infer(fit, problem, index = "scale", zeta = 0.05)
  expect_identical(fit_status(interval), "completed")
  center <- rowMeans(confint(interval))
  expect_equal(unname(center), sqrt(mean(x)), tolerance = 2e-4)
  oracle_se <- sqrt(mean((x - unname(center)^2)^2)) /
    (2 * unname(center) * sqrt(length(x)))
  expect_equal(unname(diff(drop(confint(interval)))) / (2 * qnorm(0.975)),
               oracle_se, tolerance = 1e-6)
  expect_equal(summary(interval)$intervals$estimate, unname(center))
  expect_equal(diagnostics(interval)$standard_error, c(scale = oracle_se),
               tolerance = 1e-6)
  expect_identical(diagnostics(interval)$initial_estimate, c(scale = 1.05))
})

test_that("rank-deficient directions cannot produce a regularized interval", {
  x <- seq(-1, 1, length.out = 40L)
  result <- HDEL:::inference_bridge(
    theta_hat = c(0, 0),
    g_fun = function(theta) cbind(x - sum(theta)),
    index = 1:2, xi = numeric(0L), correct_idx = integer(0L),
    zeta = 0.6, quantile = 0.05, opt_list = list(),
    ecos_control = ECOSolveR::ecos.control(), verbose = FALSE
  )
  expect_identical(result$status, "singular_projection")
  expect_lt(result$diagnostics$direction_rank, 2L)
  expect_false(result$converged)
  expect_true(all(is.nan(result$ci)))
})

test_that("joint projection reports marginal variances in the requested order", {
  x <- seq(0.2, 3, length.out = 100L)
  y <- 0.2 * x + cos(seq_along(x))
  theta <- c(u = sqrt(mean(x)), v = mean(y) - 0.5 * sqrt(mean(x)))
  g <- function(theta) cbind(x - theta[1L]^2, y - theta[2L] - 0.5 * theta[1L])
  index <- c(2L, 1L)
  result <- HDEL:::inference_bridge(
    theta_hat = theta, g_fun = g, index = index,
    xi = numeric(0L), correct_idx = integer(0L), zeta = 0.03, quantile = 0.05,
    opt_list = list(), ecos_control = ECOSolveR::ecos.control()
  )
  expect_identical(result$status, "completed")
  center <- as.numeric(result$diagnostics$profile_parameter)
  A <- result$diagnostics$transformation
  V <- crossprod(g(center) %*% A) / length(x)
  derivative <- matrix(c(-2 * center[1L], -0.5, 0, -1), nrow = 2L)
  D <- crossprod(A, derivative[, index])
  information <- crossprod(D, solve(V, D))
  oracle_se <- sqrt(diag(solve(information)) / length(x))
  expect_equal(rowMeans(result$ci), center[index])
  expect_equal(as.numeric(result$diagnostics$standard_error), oracle_se, tolerance = 1e-6)
})
