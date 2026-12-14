test_that("single MAMIS preserves draws, adaptation, weights and certificates", {
  set.seed(44719L)
  n <- 36L
  U <- matrix(stats::rnorm(n * 2L), n, 2L)
  V <- cbind(U, matrix(stats::rnorm(n * 14L, sd = 0.4), n, 14L))
  y <- drop(U %*% c(0.55, -0.35)) + stats::rnorm(n, sd = 0.45)
  moment <- Moment(model = "linearIV", x = list(U = U, V = V, y = y))
  problem <- ELproblem(moment, theta0 = c(0, 0), tuning = 0.12,
                       method = "MAMIS", start_strategy = "user")
  control <- function(w) SolverControl(
    sampling = list(mamis_iterations = 3L, initial_batch_size = 16L,
                    batch_increment = 6L),
    parallel = list(workers = w)
  )
  compare <- function(fit) {
    keep <- setdiff(names(fit@diagnostics),
                    c("stage_seconds", "final_weight_seconds", "mamis_batch_execution"))
    checks <- fit@diagnostics[keep]
    checks$control$parallel <- NULL
    checks$start$elapsed_seconds <- NULL
    list(draws = parameter_draws(fit), estimate = fit@theta,
         lambda = fit@lambda, weights = importance_weights(fit),
         log_weights = fit@log_weights, status = fit_status(fit),
         diagnostics = checks)
  }
  seed <- .Random.seed
  serial <- psolve(problem, control = control(1L), seed = 44723L)
  two <- psolve(problem, control = control(2L), seed = 44723L)
  automatic <- psolve(problem, control = control("auto"), seed = 44723L)
  expect_identical(.Random.seed, seed)
  expect_identical(fit_status(serial), "completed")
  expect_identical(compare(two), compare(serial))
  expect_identical(compare(automatic), compare(serial))
  expect_identical(diagnostics(serial)$mamis_batch_execution$reason, "serial_requested")
  execution <- diagnostics(two)$mamis_batch_execution
  expect_length(execution$stage_workers, 3L)
  expect_true(all(execution$stage_workers %in% 1:2))
  expect_identical(execution$used_workers, max(execution$stage_workers))
  expect_identical(diagnostics(automatic)$mamis_batch_execution$reason,
                   "small_multiplier_workload")
})

test_that("callback and outer-collection MAMIS use the caller path", {
  moment <- Moment(g = function(theta, x) {
    value <- x - drop(theta)
    cbind(value, value * 0.5)
  },
                   x = seq(-1, 1, length.out = 19))
  control <- SolverControl(
    sampling = list(mamis_iterations = 2L, initial_batch_size = 10L,
                    batch_increment = 3L),
    parallel = list(workers = 4L)
  )
  problem <- ELproblem(moment, theta0 = 0, tuning = 0.12,
                       method = "MAMIS", start_strategy = "user")
  fit <- psolve(problem, control = control, seed = 44729L)
  receipt <- diagnostics(fit)$mamis_batch_execution
  expect_identical(receipt$used_workers, 1L)
  expect_identical(receipt$reason, "callback_not_portable")
  collection <- mamis_runs(problem, runs = 2L, seeds = c(44729L, 44731L), control = control)
  inner <- lapply(run_results(collection), function(one) diagnostics(one)$mamis_batch_execution)
  expect_true(all(vapply(inner, function(one) identical(one$used_workers, 1L), logical(1))))
  expect_true(all(vapply(inner, function(one) identical(one$reason, "outer_collection"), logical(1))))
})
