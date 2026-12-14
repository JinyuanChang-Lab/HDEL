make_plot_mh_result <- function(seed = 1L, shift = 0) {
  set.seed(seed)
  draws <- rbind(
    mu = cumsum(stats::rnorm(40L, sd = 0.1)) + shift,
    slope = cumsum(stats::rnorm(40L, sd = 0.1)) - shift
  )
  new(
    "ELresultMH",
    theta = rowMeans(draws[, 21:40, drop = FALSE]),
    lambda = 0,
    theta_draws = draws,
    method = "MH",
    niter = 39L,
    accept_rio = 0.25,
    status = "completed",
    converged = TRUE,
    diagnostics = list(
      retained_columns = 21:40,
      warmup_iterations = 20L,
      proposal_scale_history = c(seq(0.04, 0.06, length.out = 20L),
                                 rep(0.06, 20L)),
      accepted_history = rep(c(TRUE, FALSE), 20L)
    )
  )
}

make_plot_mamis_result <- function() {
  set.seed(12104)
  draws <- matrix(stats::rnorm(40L), nrow = 2L,
                  dimnames = list(c("mu", "slope"), NULL))
  covariance <- array(0, dim = c(2L, 2L, 3L))
  covariance[, , 1L] <- diag(2L)
  covariance[, , 2L] <- diag(c(0.8, 0.6))
  covariance[, , 3L] <- diag(c(0.5, 0.4))
  new(
    "ELresultMAMIS",
    theta = setNames(rowMeans(draws), c("mu", "slope")),
    lambda = 0,
    theta_draws = draws,
    method = "MAMIS",
    niter = 20L,
    weights = seq_len(20L),
    status = "completed",
    converged = TRUE,
    diagnostics = list(
      stage_draws = c(10L, 10L),
      stage_weight_ess = c(6, 8),
      stage_positive_weights = c(10L, 10L),
      stage_inner_failures = c(0L, 0L),
      stage_domain_rejections = c(0L, 0L),
      stage_weights_valid = c(1L, 1L),
      stage_update_applied = c(1L, 1L),
      stage_covariance_min_eigenvalue = c(0.6, 0.4),
      stage_covariance_condition = c(1.3, 1.25),
      stage_seconds = c(0.1, 0.1),
      proposal_means = matrix(
        c(0, 0, 0.1, -0.1, 0.2, -0.15), nrow = 2L,
        dimnames = list(c("mu", "slope"), NULL)
      ),
      proposal_covariances = covariance,
      initial_covariance_scale = 1,
      degrees_of_freedom = 3,
      proposal_covariance_to_scale_factor = 1 / 3,
      proposal_covariance_definition = "covariance"
    )
  )
}

with_plot_device <- function(code) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)
  force(code)
}

test_that("MH plot methods expose trace, density, ACF, and proposal data", {
  fit <- make_plot_mh_result()
  trace <- with_plot_device(plot(fit, type = "trace", parameters = "mu"))
  density <- with_plot_device(plot(fit, type = "density", parameters = 1L))
  acf <- with_plot_device(plot(fit, type = "acf", parameters = c(1L, 2L)))
  proposal <- with_plot_device(plot(fit, type = "proposal"))

  expect_identical(trace$type, "trace")
  expect_identical(trace$parameters, "mu")
  expect_identical(density$type, "density")
  expect_identical(acf$parameters, c("mu", "slope"))
  expect_equal(nrow(proposal$proposal), 40L)
  expect_error(plot(fit, parameters = "missing"), "Unknown")
})

test_that("multi-chain MH plots use every completed chain", {
  fits <- list(chain1 = make_plot_mh_result(1L),
               chain2 = make_plot_mh_result(2L, 0.1))
  records <- data.frame(
    chain = 1:2, seed = c(1L, 2L), status = rep("completed", 2L),
    quality = rep("sampling-completed", 2L), usable = rep(TRUE, 2L),
    error = rep("", 2L), stringsAsFactors = FALSE
  )
  collection <- new(
    "ELresultMHChains",
    chains = fits,
    seeds = c(1L, 2L),
    initial_values = matrix(0, nrow = 2L, ncol = 2L),
    records = records,
    status = "completed",
    diagnostics = list()
  )

  trace <- with_plot_device(plot(collection, type = "trace", parameters = 1L))
  proposal <- with_plot_device(plot(collection, type = "proposal"))
  expect_length(trace$draws, 2L)
  expect_length(proposal$proposal, 2L)
})

test_that("MAMIS plots expose weights and proposal-stage diagnostics", {
  fit <- make_plot_mamis_result()
  weights <- with_plot_device(plot(fit, type = "weights"))
  ess <- with_plot_device(plot(fit, type = "ess"))
  proposal <- with_plot_device(
    plot(fit, type = "proposal", parameters = c("mu", "slope"))
  )
  covariance <- with_plot_device(plot(fit, type = "covariance"))

  expect_equal(sum(weights$weights), 1)
  expect_equal(nrow(ess$stages), 2L)
  expect_equal(dim(proposal$means), c(2L, 3L))
  expect_true(all(covariance$stages$covariance_condition > 0))
})

test_that("repeated MAMIS plots expose estimates and weight stability", {
  fits <- list(run1 = make_plot_mamis_result(),
               run2 = make_plot_mamis_result())
  fits[[2L]]@theta <- fits[[2L]]@theta + c(0.1, -0.1)
  records <- data.frame(
    run = 1:2, seed = c(1L, 2L), status = rep("completed", 2L),
    quality = rep("sampling-completed", 2L), usable = rep(TRUE, 2L),
    ess = vapply(fits, effective_sample_size, numeric(1)),
    ess_fraction = vapply(fits, effective_sample_size, numeric(1)) / 20,
    maximum_normalized_weight = vapply(
      fits, function(fit) max(importance_weights(fit)), numeric(1)
    ),
    error = rep("", 2L), stringsAsFactors = FALSE
  )
  collection <- new(
    "ELresultMAMISRuns",
    runs = fits,
    seeds = c(1L, 2L),
    initial_values = matrix(
      0, nrow = 2L, ncol = 2L,
      dimnames = list(c("mu", "slope"), NULL)
    ),
    records = records,
    status = "completed",
    diagnostics = list()
  )

  estimates <- with_plot_device(
    plot(collection, type = "estimates", parameters = "mu")
  )
  ess <- with_plot_device(plot(collection, type = "ess"))
  maximum <- with_plot_device(
    plot(collection, type = "maximum_weight")
  )
  expect_identical(estimates$parameters, "mu")
  expect_equal(dim(estimates$estimates), c(1L, 2L))
  expect_length(ess$values, 2L)
  expect_length(maximum$values, 2L)
})
