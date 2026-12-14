.sampling_plot_parameters <- function(draws, parameters = NULL) {
  dimension <- nrow(draws)
  labels <- rownames(draws)
  if (is.null(labels) || length(labels) != dimension || any(!nzchar(labels))) {
    labels <- paste0("theta", seq_len(dimension))
  }
  if (is.null(parameters)) {
    index <- seq_len(dimension)
  } else if (is.character(parameters)) {
    index <- match(parameters, labels)
    if (anyNA(index)) {
      stop("Unknown sampling parameter name(s): ",
           paste(parameters[is.na(index)], collapse = ", "), call. = FALSE)
    }
  } else if (is.numeric(parameters)) {
    index <- suppressWarnings(as.integer(parameters))
    if (!length(index) || anyNA(index) || any(parameters != index) ||
        any(index < 1L) || any(index > dimension)) {
      stop("Numeric 'parameters' must be valid integer parameter indices.",
           call. = FALSE)
    }
  } else {
    stop("'parameters' must be NULL, names, or integer indices.",
         call. = FALSE)
  }
  index <- unique(index)
  list(index = index, labels = labels[index])
}

.sampling_plot_layout <- function(panels) {
  old <- graphics::par(no.readonly = TRUE)
  if (panels > 1L) {
    columns <- ceiling(sqrt(panels))
    graphics::par(mfrow = c(ceiling(panels / columns), columns))
  }
  old
}

.sampling_density <- function(values) {
  if (length(values) < 2L || any(!is.finite(values)) ||
      stats::var(values) <= 0) return(NULL)
  stats::density(values)
}

.plot_mh_draws <- function(draws, type, parameters, colors, main = NULL, ...) {
  information <- .sampling_plot_parameters(draws[[1L]], parameters)
  old <- .sampling_plot_layout(length(information$index))
  on.exit(graphics::par(old), add = TRUE)
  for (position in seq_along(information$index)) {
    parameter <- information$index[position]
    label <- information$labels[position]
    title <- if (is.null(main)) label else if (length(information$index) == 1L) {
      main
    } else {
      paste(main, label, sep = ": ")
    }
    values <- lapply(draws, function(chain) as.numeric(chain[parameter, ]))
    if (identical(type, "trace")) {
      x_limit <- c(1, max(vapply(values, length, integer(1))))
      y_limit <- range(unlist(values, use.names = FALSE), finite = TRUE)
      graphics::plot(NA_real_, NA_real_, xlim = x_limit, ylim = y_limit,
                     xlab = "Retained draw", ylab = label, main = title, ...)
      for (chain in seq_along(values)) {
        graphics::lines(seq_along(values[[chain]]), values[[chain]],
                        col = colors[chain])
      }
    } else if (identical(type, "density")) {
      densities <- lapply(values, .sampling_density)
      finite_density <- !vapply(densities, is.null, logical(1))
      if (any(finite_density)) {
        x_limit <- range(unlist(lapply(densities[finite_density], `[[`, "x")),
                         finite = TRUE)
        y_limit <- c(0, max(unlist(lapply(
          densities[finite_density], `[[`, "y"
        )), finite = TRUE))
        graphics::plot(NA_real_, NA_real_, xlim = x_limit, ylim = y_limit,
                       xlab = label, ylab = "Density", main = title, ...)
        for (chain in which(finite_density)) {
          graphics::lines(densities[[chain]], col = colors[chain])
        }
      } else {
        constant <- values[[1L]][1L]
        graphics::plot(NA_real_, NA_real_,
                       xlim = constant + c(-1, 1), ylim = c(0, 1),
                       xlab = label, ylab = "Density", main = title, ...)
        graphics::abline(v = constant, col = colors[1L])
      }
    } else {
      acf_values <- lapply(values, function(value) {
        stats::acf(value, plot = FALSE, lag.max = min(40L, length(value) - 1L))
      })
      maximum_lag <- max(vapply(acf_values, function(value) {
        length(value$acf) - 1L
      }, integer(1)))
      graphics::plot(NA_real_, NA_real_, xlim = c(0, maximum_lag),
                     ylim = c(-1, 1), xlab = "Lag", ylab = "Autocorrelation",
                     main = title, ...)
      graphics::abline(h = 0, col = "grey80")
      for (chain in seq_along(acf_values)) {
        value <- as.numeric(acf_values[[chain]]$acf)
        graphics::lines(seq_along(value) - 1L, value, col = colors[chain])
      }
    }
    if (length(draws) > 1L && position == 1L) {
      chain_labels <- names(draws)
      if (is.null(chain_labels) || any(!nzchar(chain_labels))) {
        chain_labels <- paste0("chain", seq_along(draws))
      }
      graphics::legend("topright", legend = chain_labels, col = colors,
                       lty = 1, bty = "n", cex = 0.75)
    }
  }
  information
}

.plot_mh_proposals <- function(histories, colors, main = NULL, ...) {
  iterations <- max(vapply(histories, nrow, integer(1)))
  scales <- unlist(lapply(histories, `[[`, "proposal_scale"), use.names = FALSE)
  graphics::plot(
    NA_real_, NA_real_, xlim = c(1, iterations),
    ylim = range(scales, finite = TRUE), xlab = "Iteration",
    ylab = "Proposal scale",
    main = if (is.null(main)) "MH proposal scale" else main, ...
  )
  for (chain in seq_along(histories)) {
    graphics::lines(histories[[chain]]$iteration,
                    histories[[chain]]$proposal_scale, col = colors[chain])
  }
  if (length(histories) > 1L) {
    chain_labels <- names(histories)
    if (is.null(chain_labels) || any(!nzchar(chain_labels))) {
      chain_labels <- paste0("chain", seq_along(histories))
    }
    graphics::legend("topright", legend = chain_labels, col = colors,
                     lty = 1, bty = "n", cex = 0.75)
  }
}

#' Sampling diagnostic plots
#'
#' Base-R diagnostic plots for MH draws and proposal adaptation and for MAMIS
#' weights and proposal stages. Plotting never changes a fitted result and the
#' data used for the display are returned invisibly.
#'
#' @param x An `ELresultMH`, `ELresultMHChains`, `ELresultMAMIS`, or
#'   `ELresultMAMISRuns` object.
#' @param type Plot type. MH accepts `"trace"`, `"density"`, `"acf"`, and
#'   `"proposal"`; MAMIS accepts `"weights"`, `"ess"`, `"proposal"`, and
#'   `"covariance"`. Repeated MAMIS accepts `"estimates"`, `"ess"`, and
#'   `"maximum_weight"`.
#' @param parameters Optional parameter names or integer indices.
#' @param main Optional plot title.
#' @param ... Additional graphical parameters passed to the base plotting
#'   function that initializes each panel.
#' @return Invisibly, a list containing the plotted draws or proposal history.
#' @md
#' @name sampling-plots
NULL

#' @rdname sampling-plots
#' @export
plot.ELresultMH <- function(x,
                            type = c("trace", "density", "acf", "proposal"),
                            parameters = NULL, main = NULL, ...) {
  type <- match.arg(type)
  if (identical(type, "proposal")) {
    history <- proposal_history(x)
    .plot_mh_proposals(list(history), colors = 1L, main = main, ...)
    return(invisible(list(type = type, proposal = history)))
  }
  draws <- list(parameter_draws(x, retained = TRUE))
  information <- .plot_mh_draws(
    draws, type, parameters, colors = 1L, main = main, ...
  )
  invisible(list(type = type, parameters = information$labels, draws = draws))
}

#' @rdname sampling-plots
#' @export
plot.ELresultMHChains <- function(
    x, type = c("trace", "density", "acf", "proposal"),
    parameters = NULL, main = NULL, ...) {
  type <- match.arg(type)
  fits <- chain_results(x, successful = TRUE)
  if (!length(fits)) stop("No completed MH chain is available to plot.",
                          call. = FALSE)
  colors <- seq_along(fits)
  if (identical(type, "proposal")) {
    histories <- lapply(fits, proposal_history)
    .plot_mh_proposals(histories, colors = colors, main = main, ...)
    return(invisible(list(type = type, proposal = histories)))
  }
  draws <- lapply(fits, parameter_draws, retained = TRUE)
  information <- .plot_mh_draws(
    draws, type, parameters, colors = colors, main = main, ...
  )
  invisible(list(type = type, parameters = information$labels, draws = draws))
}

#' @rdname sampling-plots
#' @export
plot.ELresultMAMIS <- function(
    x, type = c("weights", "ess", "proposal", "covariance"),
    parameters = NULL, main = NULL, ...) {
  type <- match.arg(type)
  history <- proposal_history(x)
  if (identical(type, "weights")) {
    weights <- importance_weights(x)
    graphics::plot(
      seq_along(weights), weights, type = "h", xlab = "Draw",
      ylab = "Normalized weight",
      main = if (is.null(main)) "MAMIS importance weights" else main, ...
    )
    return(invisible(list(type = type, weights = weights)))
  }
  if (identical(type, "ess")) {
    stages <- history$stages
    if (!nrow(stages) || any(!is.finite(stages$ess_fraction))) {
      stop("The MAMIS result does not contain finite stage ESS history.",
           call. = FALSE)
    }
    graphics::plot(
      stages$stage, stages$ess_fraction, type = "b", xlab = "Stage",
      ylab = "ESS fraction",
      main = if (is.null(main)) "MAMIS stage ESS" else main, ...
    )
    return(invisible(list(type = type, stages = stages)))
  }
  if (identical(type, "covariance")) {
    stages <- history$stages
    if (!nrow(stages) || any(!is.finite(stages$covariance_condition)) ||
        any(stages$covariance_condition <= 0)) {
      stop(
        "The MAMIS result does not contain positive finite covariance conditioning history.",
        call. = FALSE
      )
    }
    graphics::plot(
      stages$stage, stages$covariance_condition, type = "b",
      log = "y", xlab = "Stage", ylab = "Covariance condition number",
      main = if (is.null(main)) "MAMIS covariance conditioning" else main,
      ...
    )
    return(invisible(list(type = type, stages = stages)))
  }

  means <- history$means
  if (!is.matrix(means) || !nrow(means) || !ncol(means) ||
      any(!is.finite(means))) {
    stop("The MAMIS result does not contain finite proposal-mean history.",
         call. = FALSE)
  }
  information <- .sampling_plot_parameters(
    matrix(0, nrow = nrow(means), ncol = 1L,
           dimnames = list(rownames(parameter_draws(x)), NULL)),
    parameters
  )
  selected <- means[information$index, , drop = FALSE]
  graphics::matplot(
    seq.int(0L, ncol(selected) - 1L), t(selected), type = "o", lty = 1,
    pch = seq_along(information$labels),
    col = seq_along(information$labels),
    xlab = "Proposal stage", ylab = "Proposal mean",
    main = if (is.null(main)) "MAMIS proposal means" else main, ...
  )
  if (length(information$labels) > 1L) {
    graphics::legend("topright", legend = information$labels,
                     col = seq_along(information$labels), lty = 1, bty = "n")
  }
  invisible(list(type = type, parameters = information$labels, means = selected))
}

#' @rdname sampling-plots
#' @export
plot.ELresultMAMISRuns <- function(
    x, type = c("estimates", "ess", "maximum_weight"),
    parameters = NULL, main = NULL, ...) {
  type <- match.arg(type)
  report <- sampling_diagnostics(x)
  if (!nrow(report$weights)) {
    stop("No numerically eligible MAMIS run is available to plot.",
         call. = FALSE)
  }
  if (identical(type, "ess")) {
    values <- report$weights$ess_fraction
    graphics::plot(
      report$weights$run, values, type = "b", pch = 1L,
      xlab = "Run", ylab = "ESS fraction",
      main = if (is.null(main)) "MAMIS run ESS" else main, ...
    )
    return(invisible(list(type = type, runs = report$weights$run,
                          values = values)))
  }
  if (identical(type, "maximum_weight")) {
    values <- report$weights$maximum_normalized_weight
    graphics::plot(
      report$weights$run, values, type = "b", pch = 1L,
      xlab = "Run", ylab = "Maximum normalized weight",
      main = if (is.null(main)) "MAMIS maximum weights" else main, ...
    )
    return(invisible(list(type = type, runs = report$weights$run,
                          values = values)))
  }

  estimates <- report$estimate_matrix
  information <- .sampling_plot_parameters(
    matrix(
      0, nrow = nrow(estimates), ncol = 1L,
      dimnames = list(report$parameters$parameter, NULL)
    ),
    parameters
  )
  old <- .sampling_plot_layout(length(information$index))
  on.exit(graphics::par(old), add = TRUE)
  run_index <- report$weights$run
  for (position in seq_along(information$index)) {
    parameter <- information$index[position]
    label <- information$labels[position]
    title <- if (is.null(main)) label else if (length(information$index) == 1L) {
      main
    } else {
      paste(main, label, sep = ": ")
    }
    values <- estimates[parameter, ]
    graphics::plot(
      run_index, values, type = "b", pch = 1L,
      xlab = "Run", ylab = "Estimate", main = title, ...
    )
    graphics::abline(h = mean(values), lty = 2L, col = "grey40")
  }
  invisible(list(
    type = type, parameters = information$labels,
    runs = run_index,
    estimates = estimates[information$index, , drop = FALSE]
  ))
}
