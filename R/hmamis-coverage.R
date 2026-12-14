.builtin_moment_data <- function(model, x) {
  allowed <- c("linear", "logistic", "linearIV", "logisticIV", "mean")
  if (!is.character(model) || length(model) != 1L || !model %in% allowed) {
    stop("'model' must be 'linear', 'logistic', 'linearIV', 'logisticIV', or 'mean'.",
         call. = FALSE)
  }
  if (model == "mean") return(.mean_moment_data(x))
  if (!is.list(x) || !all(c("U", "y") %in% names(x)) ||
      anyDuplicated(names(x)) || any(!names(x) %in% c("U", "V", "y"))) {
    stop("A structured Moment requires x = list(U = ..., V = ..., y = ...).",
         call. = FALSE)
  }
  U <- x$U
  y <- x$y
  iv <- model %in% c("linearIV", "logisticIV")
  V <- if (is.null(x$V) && !iv) U else x$V
  if (!is.matrix(U) || !is.numeric(U) || any(!is.finite(U)) ||
      nrow(U) < 2L || ncol(U) < 1L || !is.matrix(V) || !is.numeric(V) ||
      any(!is.finite(V)) || nrow(V) != nrow(U) || ncol(V) < 1L ||
      !is.numeric(y) || !is.null(dim(y)) || length(y) != nrow(U) ||
      any(!is.finite(y))) {
    stop("Structured Moment data must contain finite, row-aligned matrices and responses.",
         call. = FALSE)
  }
  if (!iv && !isTRUE(all.equal(U, V, tolerance = 0, check.attributes = FALSE))) {
    stop("For a non-IV structured Moment, V must equal U.", call. = FALSE)
  }
  binary <- model %in% c("logistic", "logisticIV")
  if (binary && any(!y %in% c(0, 1))) {
    stop("A logistic structured Moment requires a binary response.", call. = FALSE)
  }
  storage.mode(U) <- storage.mode(V) <- "double"
  structure(list(U = U, V = if (iv) V else U, y = as.numeric(y), model = model,
                 n = nrow(U), p = ncol(U), r = ncol(V), binary = binary),
            class = c("HDELHMAMISModelData", "list"))
}

.builtin_moment_values <- function(theta, x) {
  if (!is.numeric(theta) || length(theta) != x$p || any(!is.finite(theta))) {
    stop("The parameter vector must match the structured moment design.",
         call. = FALSE)
  }
  predictor <- drop(x$U %*% theta)
  response <- if (x$binary) stats::plogis(predictor) else predictor
  x$V * (x$y - response)
}

.with_hmamis_coverage_rng <- function(seed, expression) {
  if (is.null(seed)) return(.with_sampling_rng(seed, expression))
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) caller_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) {
      assign(".Random.seed", caller_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  .with_sampling_rng(seed, expression)
}


