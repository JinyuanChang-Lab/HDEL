test_that("HMAMIS keeps a working public route without native RHS precision", {
  local_mocked_bindings(
    hmamis_rhs_native_available = function() FALSE,
    hmamis_rhs_cache_trial = function(...) stop("native route should not be called"),
    .package = "HDEL"
  )
  set.seed(537L)
  n <- 12L
  p <- 15L
  U <- matrix(rnorm(n * p), n)
  V <- cbind(U, matrix(rnorm(n * 3L), n))
  y <- 0.4 * U[, 1L] + rnorm(n, sd = 0.3)
  model <- Moment(model = "linearIV", x = list(U = U, V = V, y = y))
  for (method in c("soft", "hard")) {
    control <- SolverControl(hmamis = list(scheme = method, batch_sizes = c(4L, 5L)),
                             parallel = list(workers = 1L))
    problem <- ELproblem(model, parameter_dim = p, method = "HMAMIS", tuning = 0.4,
                         prior = Prior(family = "rhs", dim = p, s0 = 2L),
                         control = control)
    fit <- psolve(problem)
    expect_identical(fit_status(fit), "completed")
    expect_true(diagnostics(fit)$certified)
    expect_identical(diagnostics(fit)$proposal_scope, "compact")
    expect_identical(diagnostics(fit)$proposal_reason, "native_precision_unavailable")
    expect_identical(dim(parameter_draws(fit)), c(p, 9L))
    for (type in c("ordinary", "eq4")) {
      w <- importance_weights(fit, type = type)
      expect_true(all(is.finite(w)))
      expect_equal(sum(w), 1)
    }
  }
})
