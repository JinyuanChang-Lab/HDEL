# The PG example has n < p and n < r; the MH/MAMIS example has fixed p.

library(HDEL)
source(system.file("examples", "guide-examples.R", package = "HDEL"))

make_high_dimensional_design <- function(n = 20L, p = 30L, r = 40L) {
  theta <- numeric(p)
  loading <- matrix(rnorm(r * p, sd = 0.08 / sqrt(p)), r, p)
  loading[seq_len(p), ] <- diag(p)
  noise <- matrix(rnorm(n * r, sd = 0.35), n, r)
  list(
    n = n, p = p, r = r, theta = theta,
    loading = loading, noise = noise
  )
}

high <- make_high_dimensional_design()
high_moment <- Moment(
  g = function(theta, data) {
    shift <- drop(data$loading %*% (theta - data$theta))
    sweep(data$noise, 2L, shift, "+")
  },
  x = high
)
high_problem <- ELproblem(
  high_moment,
  parameter_names = paste0("theta", seq_len(high$p)),
  method = "PG",
  tuning = 0.08,
  tau = 0.05
)

# Use the default zero start unless theta0 is supplied.
high_fit <- psolve(high_problem)

# Compare a user-supplied tuning grid by BIC.
high_tuning <- tune(
  high_problem,
  TuningGrid(tau = c(0.035, 0.04), tuning = 0.08),
  eligibility = "finite"
)

# Inference and over-identification testing reuse the fitted problem.
high_interval <- infer(
  high_fit, high_problem, index = "theta1", zeta = 0.20
)
high_overid <- overid_test(
  high_fit,
  high_problem,
  J = seq.int(high$p + 1L, high$r),
  control = overid_control(simulations = 100L)
)

# A one-stage misspecification problem with one moment known to be valid.
x <- hdel_guide_data("misspec")
known_moment <- Moment(
  g = function(theta, x) x - theta[1L],
  x = x
)
known_problem <- ELproblem(
  known_moment,
  theta0 = c(mu = 0),
  method = "MISSPEC",
  misspecification = Misspecification(
    xi_tuning = 0.05,
    lambda_tuning = 0.08,
    valid_moments = 1L,
    penalize_theta = FALSE
  )
)
known_fit <- psolve(known_problem)

# Use two stages when no known-valid subset is supplied.
unknown_problem <- ELproblem(
  known_moment,
  theta0 = c(mu = median(colMeans(x))),
  method = "MISSPEC",
  start_strategy = "user",
  misspecification = Misspecification(
    xi_tuning = 0.04,
    lambda_tuning = 0.07,
    weight_floor = 0.10,
    penalize_theta = FALSE,
    adaptive_floor = 1e-8
  ),
  control = SolverControl("accurate")
)
unknown_fit <- psolve(unknown_problem)

n_sampling <- 20L
r_sampling <- 30L
moment_index <- seq_len(r_sampling)
instrument_covariance <- 0.35^abs(outer(moment_index, moment_index, "-"))
instruments <- matrix(rnorm(n_sampling * r_sampling), n_sampling) %*%
  chol(instrument_covariance)
design <- cbind(1, instruments[, 1L])
beta <- c(0.20, -0.15)
y <- drop(design %*% beta + rnorm(n_sampling, sd = 0.6))
sampling_data <- list(y = y, design = design, instruments = instruments)
sampling_moment <- Moment(
  g = function(theta, data) {
    residual <- data$y - drop(data$design %*% theta)
    residual * data$instruments
  },
  x = sampling_data
)
sampling_control <- SolverControl(sampling = list(
  mh_iterations = 120L,
  burn_in = 60L,
  acceptance_rate_range = c(0.01, 0.95),
  mamis_iterations = 4L,
  initial_batch_size = 20L,
  batch_increment = 10L,
  minimum_ess_fraction = 0,
  maximum_inner_failure_fraction = 0.5
))
sampling_prior <- Prior(
  mu = c(beta1 = 0, beta2 = 0),
  Sigma = diag(2) * 4
)

mh_problem <- ELproblem(
  sampling_moment,
  theta0 = c(beta1 = 0, beta2 = 0),
  method = "MH",
  tuning = 0.20,
  prior = sampling_prior,
  control = sampling_control
)
mh_fit <- mh_chains(
  mh_problem,
  chains = 2L
)

mamis_problem <- ELproblem(
  sampling_moment,
  theta0 = c(beta1 = 0, beta2 = 0),
  method = "MAMIS",
  tuning = 0.20,
  prior = sampling_prior,
  control = sampling_control
)
mamis_fit <- mamis_runs(
  mamis_problem,
  runs = 2L
)

# Keep the fitted objects and compact analyses available after source().
hdel_example_results <- list(
  high_dimensional = high_fit,
  tuning = high_tuning,
  selected_tuning_fit = selected_fit(high_tuning),
  interval = high_interval,
  overidentification = high_overid,
  known_validity = known_fit,
  unknown_validity = unknown_fit,
  mh = mh_fit,
  mamis = mamis_fit,
  high_dimensional_summary = summary(high_fit),
  high_dimensional_diagnostics = diagnose(high_fit),
  mh_summary = sampling_summary(mh_fit),
  mamis_summary = sampling_summary(mamis_fit)
)

workflow_status <- data.frame(
  workflow = c(
    "high-dimensional PG", "known-validity profile",
    "unknown-validity profile", "MH chains", "MAMIS runs"
  ),
  status = c(
    fit_status(high_fit), fit_status(known_fit), fit_status(unknown_fit),
    fit_status(mh_fit), fit_status(mamis_fit)
  ),
  stringsAsFactors = FALSE
)
print(workflow_status, row.names = FALSE)

invisible(hdel_example_results)
