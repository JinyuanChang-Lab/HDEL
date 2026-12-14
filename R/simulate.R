.validate_example_integer <- function(value, name, minimum = 1L) {
  integer_value <- suppressWarnings(as.integer(value))
  if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
      !is.finite(value) || is.na(integer_value) || value != integer_value ||
      integer_value < minimum) {
    stop("'", name, "' must be one integer not smaller than ", minimum, ".",
         call. = FALSE)
  }
  integer_value
}

.validate_example_number <- function(value, name, lower = -Inf,
                                     upper = Inf, lower_open = FALSE,
                                     upper_open = FALSE) {
  valid <- is.numeric(value) && length(value) == 1L && !is.na(value) &&
    is.finite(value)
  if (valid) {
    valid <- if (lower_open) value > lower else value >= lower
    valid <- valid && if (upper_open) value < upper else value <= upper
  }
  if (!valid) {
    stop("Invalid '", name, "' for the example generator.", call. = FALSE)
  }
  as.numeric(value)
}

.with_example_rng <- function(seed, expression) {
  if (!is.null(seed)) {
    integer_seed <- suppressWarnings(as.integer(seed))
    if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) ||
        !is.finite(seed) || is.na(integer_seed) || seed != integer_seed ||
        integer_seed < 0L) {
      stop("'seed' must be NULL or one non-negative integer.", call. = FALSE)
    }
  }
  kind <- RNGkind()
  had_state <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  caller_state <- if (had_state) {
    get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  } else integer(0)
  if (!is.null(seed)) {
    on.exit({
      if (had_state) {
        assign(".Random.seed", caller_state, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv,
                        inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(as.integer(seed))
  }
  list(
    value = force(expression),
    rng = list(
      rng_kind = unname(kind),
      seed_supplied = !is.null(seed),
      seed = if (is.null(seed)) NA_integer_ else as.integer(seed)
    )
  )
}

.draw_gaussian_rows <- function(n, covariance) {
  factor <- tryCatch(chol(covariance), error = function(error) error)
  if (inherits(factor, "error")) {
    stop("The requested covariance matrix is not positive definite.",
         call. = FALSE)
  }
  matrix(stats::rnorm(n * nrow(covariance)), nrow = n) %*% factor
}

#' Generate the high-dimensional linear inference example
#'
#' Generates the parameter vector and compound-symmetry predictor design used
#' in the linear-regression numerical example of Chang et al. (2021). The
#' observation-by-parameter estimating function is
#' \eqn{Z_i(Y_i-Z_i^T\theta)}. A Gaussian error scale is explicit so that
#' package experiments do not hide a distributional choice.
#'
#' @param n Number of observations.
#' @param p Parameter and moment dimension; at least 10.
#' @param error_sd Positive Gaussian error standard deviation.
#' @param seed Optional non-negative integer. A supplied seed restores the
#'   caller's RNG state.
#' @return An HDELExampleData list with data, truth, a ready-to-use Moment
#'   object, dimensions, and design metadata.
#' @references Chang, J., Chen, S. X., Tang, C. Y., and Wu, T. T. (2021).
#' High-dimensional empirical likelihood inference. Biometrika 108, 127-147.
#' @md
#' @export
simulate_hdel_linear <- function(n = 50L, p = 100L, error_sd = 1,
                                 seed = NULL) {
  n <- .validate_example_integer(n, "n")
  p <- .validate_example_integer(p, "p", minimum = 10L)
  error_sd <- .validate_example_number(
    error_sd, "error_sd", lower = 0, lower_open = TRUE
  )
  generated <- .with_example_rng(seed, {
    covariance <- matrix(0.5, nrow = p, ncol = p)
    diag(covariance) <- 1
    predictors <- .draw_gaussian_rows(n, covariance)
    theta <- numeric(p)
    theta[seq_len(10L)] <- c(1.5, 1.2, 1, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3)
    names(theta) <- paste0("theta", seq_len(p))
    response <- drop(predictors %*% theta) +
      stats::rnorm(n, sd = error_sd)
    colnames(predictors) <- names(theta)
    list(y = response, z = predictors, theta = theta)
  })
  data <- generated$value[c("y", "z")]
  moment_function <- function(theta, data) {
    if (length(theta) != ncol(data$z)) {
      stop("The parameter length does not match the predictor dimension.",
           call. = FALSE)
    }
    residual <- data$y - drop(data$z %*% theta)
    values <- data$z * residual
    colnames(values) <- colnames(data$z)
    values
  }
  structure(
    list(
      data = data,
      theta = generated$value$theta,
      moment = Moment(g = moment_function, x = data),
      dimensions = c(n = n, p = p, r = p),
      metadata = list(
        reference = "Chang_et_al_2021_section_5.1_example_1",
        design_scope =
          "paper_parameter_and_predictor_design_with_explicit_Gaussian_error",
        error_sd = error_sd,
        rng = generated$rng
      )
    ),
    class = "HDELExampleData"
  )
}

#' Generate the high-dimensional over-identification example
#'
#' Implements the normal-mean design in Section 5.2 of Chang et al. (2021).
#' The first p moments are \eqn{X-\theta}; the extra moment is
#' \eqn{X_1^2-\theta_1^2-25}. The null is a = 1, while values below one
#' generate the paper's misspecified alternatives.
#'
#' @param n Number of observations.
#' @param p Parameter dimension; the moment dimension is p + 1.
#' @param a Positive first-coordinate variance multiplier.
#' @param rho Off-diagonal covariance value.
#' @param seed Optional non-negative integer. A supplied seed restores the
#'   caller's RNG state.
#' @return An HDELExampleData list with data, truth, a ready-to-use Moment
#'   object, dimensions, and design metadata.
#' @references Chang, J., Chen, S. X., Tang, C. Y., and Wu, T. T. (2021).
#' High-dimensional empirical likelihood inference. Biometrika 108, 127-147.
#' @md
#' @export
simulate_hdel_overid <- function(n = 50L, p = 100L, a = 1, rho = 0.3,
                                 seed = NULL) {
  n <- .validate_example_integer(n, "n")
  p <- .validate_example_integer(p, "p")
  a <- .validate_example_number(a, "a", lower = 0, lower_open = TRUE)
  rho <- .validate_example_number(
    rho, "rho", lower = -1, upper = 1,
    lower_open = TRUE, upper_open = TRUE
  )
  generated <- .with_example_rng(seed, {
    covariance <- matrix(rho, nrow = p, ncol = p)
    diag(covariance) <- 1
    covariance[1L, 1L] <- 25 * a
    theta <- numeric(p)
    theta[1L] <- 5
    names(theta) <- paste0("theta", seq_len(p))
    observations <- sweep(
      .draw_gaussian_rows(n, covariance), 2L, theta, "+"
    )
    colnames(observations) <- paste0("x", seq_len(p))
    list(x = observations, theta = theta, covariance = covariance)
  })
  moment_function <- function(theta, x) {
    if (length(theta) != ncol(x)) {
      stop("The parameter length does not match the data dimension.",
           call. = FALSE)
    }
    base <- sweep(x, 2L, theta, "-")
    extra <- x[, 1L]^2 - theta[1L]^2 - 25
    values <- cbind(base, extra)
    colnames(values) <- c(
      paste0("mean", seq_len(ncol(x))), "second_moment1"
    )
    values
  }
  structure(
    list(
      data = generated$value$x,
      theta = generated$value$theta,
      moment = Moment(g = moment_function, x = generated$value$x),
      dimensions = c(n = n, p = p, r = p + 1L),
      metadata = list(
        reference = "Chang_et_al_2021_section_5.2",
        null = isTRUE(all.equal(a, 1)),
        a = a,
        rho = rho,
        covariance = generated$value$covariance,
        rng = generated$rng
      )
    ),
    class = "HDELExampleData"
  )
}

#' Generate the repeated-measurement inference example
#'
#' Implements the repeated-measurement regression design in Section 5.1 of
#' Chang et al. (2021). Each subject has three measurements and two working
#' correlation matrices, producing r = 2p estimating equations.
#'
#' @param n Number of subjects.
#' @param p Parameter dimension; at least five.
#' @param seed Optional non-negative integer. A supplied seed restores the
#'   caller's RNG state.
#' @return An HDELExampleData list with subject-level data, truth, a
#'   ready-to-use Moment object, dimensions, and design metadata.
#' @references Chang, J., Chen, S. X., Tang, C. Y., and Wu, T. T. (2021).
#' High-dimensional empirical likelihood inference. Biometrika 108, 127-147.
#' @md
#' @export
simulate_hdel_repeated <- function(n = 50L, p = 100L, seed = NULL) {
  n <- .validate_example_integer(n, "n")
  p <- .validate_example_integer(p, "p", minimum = 5L)
  measurements <- 3L
  generated <- .with_example_rng(seed, {
    coordinate <- seq_len(p)
    predictor_covariance <- 0.3^abs(outer(coordinate, coordinate, "-"))
    error_covariance <- matrix(0.5, measurements, measurements)
    diag(error_covariance) <- 1
    predictor_rows <- .draw_gaussian_rows(
      n * measurements, predictor_covariance
    )
    predictors <- array(
      predictor_rows, dim = c(n, measurements, p),
      dimnames = list(
        subject = paste0("subject", seq_len(n)),
        measurement = paste0("time", seq_len(measurements)),
        parameter = paste0("theta", seq_len(p))
      )
    )
    theta <- numeric(p)
    theta[c(1L, 2L, 5L)] <- c(3, 1.5, 2)
    names(theta) <- paste0("theta", seq_len(p))
    errors <- .draw_gaussian_rows(n, error_covariance)
    response <- matrix(0, nrow = n, ncol = measurements)
    for (subject in seq_len(n)) {
      subject_predictors <- matrix(
        predictors[subject, , ], nrow = measurements, ncol = p
      )
      response[subject, ] <- drop(
        subject_predictors %*% theta
      ) + errors[subject, ]
    }
    list(
      y = response, z = predictors, theta = theta,
      predictor_covariance = predictor_covariance,
      error_covariance = error_covariance
    )
  })
  data <- generated$value[c("y", "z")]
  moment_function <- function(theta, data) {
    p <- dim(data$z)[3L]
    if (length(theta) != p) {
      stop("The parameter length does not match the predictor dimension.",
           call. = FALSE)
    }
    m <- ncol(data$y)
    working_independence <- diag(m)
    working_compound <- matrix(0.5, m, m)
    diag(working_compound) <- 1
    result <- matrix(0, nrow = nrow(data$y), ncol = 2L * p)
    for (subject in seq_len(nrow(data$y))) {
      predictors <- matrix(data$z[subject, , ], nrow = m, ncol = p)
      residual <- data$y[subject, ] - drop(predictors %*% theta)
      result[subject, ] <- c(
        drop(crossprod(predictors, working_independence %*% residual)),
        drop(crossprod(predictors, working_compound %*% residual))
      )
    }
    colnames(result) <- c(
      paste0("independence_", seq_len(p)),
      paste0("compound_", seq_len(p))
    )
    result
  }
  structure(
    list(
      data = data,
      theta = generated$value$theta,
      moment = Moment(g = moment_function, x = data),
      dimensions = c(n = n, p = p, r = 2L * p),
      metadata = list(
        reference = "Chang_et_al_2021_section_5.1_example_2",
        measurements = measurements,
        working_correlations = c("independence", "compound_symmetry_0.5"),
        predictor_covariance = generated$value$predictor_covariance,
        error_covariance = generated$value$error_covariance,
        rng = generated$rng
      )
    ),
    class = "HDELExampleData"
  )
}

#' @export
print.HDELExampleData <- function(x, ...) {
  cat("HDEL Example Data\n",
      "------------------\n", sep = "")
  cat("reference :", x$metadata$reference, "\n")
  cat("n / p / r :", paste(x$dimensions, collapse = " / "), "\n")
  cat("moment    : ready to use with ELproblem()\n")
  invisible(x)
}
