fit_configuration_design <- function() {
  set.seed(8801L)
  n <- 16L
  p <- 24L
  r <- 32L
  loading <- matrix(rnorm(r * p, sd = 0.08 / sqrt(p)), r, p)
  loading[seq_len(p), ] <- diag(p)
  list(loading = loading, noise = matrix(rnorm(n * r, sd = 0.35), n, r))
}

test_that("inference and testing are bound to the fitted moment problem", {
  design <- fit_configuration_design()
  state <- new.env(parent = emptyenv())
  state$shift <- 0
  g <- function(theta, x) {
    sweep(x$noise + state$shift, 2L, drop(x$loading %*% theta), "+")
  }
  model <- Moment(g = g, x = design)
  parameter_names <- paste0("theta", seq_len(ncol(design$loading)))
  make_problem <- function(moment, tuning = 0.08, names = parameter_names) {
    ELproblem(moment, parameter_names = names, method = "PG",
              tuning = tuning, tau = 0.05)
  }
  problem <- make_problem(model)
  fit <- psolve(problem, tuning = 0.09)
  expect_identical(fit_status(fit), "converged")
  conf <- diagnostics(fit)$fit_configuration
  expect_equal(conf$lambda_tuning, 0.09)
  expect_equal(conf$theta_tuning, 0.05)
  expect_identical(conf$parameter_names, parameter_names)
  expect_identical(conf$multiplier_penalty$type, "L1")
  expect_identical(conf$parameter_penalty$type, "SCAD")
  expect_identical(conf$moment$dimension, c(16L, 32L))

  control <- overid_control(simulations = 100L)
  test <- overid_test(fit, problem, J = 1:4, control = control, seed = 515L)
  reference <- overid_test(fit, make_problem(model, tuning = 0.09), J = 1:4,
                            control = control, seed = 515L)
  expect_equal(diagnostics(test)$bias_eta, diagnostics(reference)$bias_eta)
  expect_equal(abs(diagnostics(test)$bias_eta), rep(0.09, length(test@Rn)))
  expect_equal(test@p_value, reference@p_value)
  expect_true(diagnostics(test)$bias_inner_kkt_passed)

  ci <- infer(fit, problem, index = 1L, zeta = 0.2)
  expect_s4_class(ci, "ELinference")
  expect_identical(diagnostics(ci)$fit_binding, "probes_verified")
  restored <- unserialize(serialize(list(fit = fit, problem = problem), NULL))
  expect_equal(
    confint(infer(restored$fit, restored$problem, index = 1L, zeta = 0.2)),
    confint(ci)
  )

  other_design <- design
  other_design$noise[, 1L] <- other_design$noise[, 1L] + 0.01
  other <- make_problem(Moment(g = g, x = other_design))
  expect_error(infer(fit, other, index = 1L, zeta = 0.2), "same Moment")
  expect_error(overid_test(fit, other), "same Moment")
  wrong_order <- make_problem(model, names = rev(parameter_names))
  expect_error(overid_test(fit, wrong_order), "parameter names or order")

  # The same Moment can refer to mutable data or a live callback environment.
  state$shift <- 0.01
  expect_error(infer(fit, problem, index = 1L, zeta = 0.2), "matrix has changed")
  expect_error(overid_test(fit, problem), "matrix has changed")
})

test_that("the selected BIC fit retains its candidate tuning", {
  design <- fit_configuration_design()
  model <- Moment(g = function(theta, x) {
    sweep(x$noise, 2L, drop(x$loading %*% theta), "+")
  }, x = design)
  problem <- ELproblem(model, parameter_dim = ncol(design$loading),
                       method = "PG", tuning = 0.08, tau = 0.05)
  grid <- TuningGrid("custom", xi_tuning = 0.05, lambda_tuning = 0.09)
  fit <- selected_fit(tune(problem, grid))
  expect_s4_class(fit, "ELresult")
  expect_equal(diagnostics(fit)$fit_configuration$lambda_tuning, 0.09)
  result <- overid_test(fit, problem, J = 1:4,
                        control = overid_control(simulations = 100L), seed = 515L)
  expect_equal(abs(diagnostics(result)$bias_eta), rep(0.09, length(result@Rn)))
  expect_identical(diagnostics(result)$fit_binding, "probes_verified")
})

test_that("legacy anchor matches do not prove that the callback is unchanged", {
  design <- fit_configuration_design()
  state <- new.env(parent = emptyenv())
  state$scale <- 1
  model <- Moment(g = function(theta, x) {
    sweep(x$noise, 2L, drop(x$loading %*% (state$scale * theta)), "+")
  }, x = design)
  problem <- ELproblem(model, parameter_dim = ncol(design$loading),
                       tuning = .08, tau = .05)
  fit <- psolve(problem)
  expect_identical(fit_status(fit), "converged")
  expect_length(diagnostics(fit)$fit_configuration$moment$probes, 2L)
  old_fit <- fit
  old_fit@diagnostics$fit_configuration$version <- 1L
  old_fit@diagnostics$fit_configuration$moment$probes <- NULL

  state$scale <- 2
  expect_error(infer(fit, problem, index = 1L, zeta = .2), "matrix has changed")
  expect_error(overid_test(fit, problem), "matrix has changed")
  old_ci <- infer(old_fit, problem, index = 1L, zeta = .2)
  expect_identical(diagnostics(old_ci)$fit_binding, "legacy_anchor_only")
})

test_that("fixed formula design is checked even if the anchor matrix is unchanged", {
  dat <- data.frame(y = c(2, 3, 5, 7), x = 1:4, z = c(1, -1, 1, -1))
  moment <- Moment(g = y ~ 0 + x, x = ~ 0 + z, data = dat)
  problem <- ELproblem(moment, parameter_names = "x", tuning = .2, tau = .05)
  fit <- psolve(problem)
  expect_identical(HDEL:::.check_fit_configuration(fit, problem, "infer")$status,
                   "design_verified")
  e <- environment(moment@moment_fun)
  e$X[] <- 2 * e$X
  expect_error(HDEL:::.check_fit_configuration(fit, problem, "infer"),
               "moment design has changed")
})
