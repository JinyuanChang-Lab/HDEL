setClass("elprior", contains = "VIRTUAL")

setClass("Prior",
         contains = "elprior",
         slots = c(
           family = "character",
           dimension = "integer",
           density = "function",
           log_scale = "logical",
           mu = "numeric",
           Sigma = "matrix"
         ),
         validity = function(object) {
           if (length(object@family) != 1L ||
               !object@family %in% c("gaussian", "custom"))
             return("'family' must be either 'gaussian' or 'custom'")

           d <- object@dimension
           if (length(d) != 1L || is.na(d) || d <= 0L)
             return("'dimension' must be one positive integer")

           if (object@family == "gaussian") {
             if (length(object@mu) != d ||
                 any(dim(object@Sigma) != c(d, d)) ||
                 !isSymmetric(object@Sigma))
               return("'Sigma' must be a symmetric d by d matrix")

             if (any(eigen(object@Sigma, only.values = TRUE)$values <= 0))
               return("'Sigma' must be positive definite")
           }

           if (length(object@log_scale) != 1L || is.na(object@log_scale))
             return("'log_scale' must be TRUE or FALSE")

           TRUE
         })

setMethod("prior_dim", "Prior", function(object) {
  object@dimension
})

setClass(
  "ELRHSPrior",
  contains = "elprior",
  slots = c(dimension = "integer", s0 = "integer",
            parameter_bound = "numeric", slab = "numeric"),
  validity = function(object) {
    if (length(object@dimension) != 1L || is.na(object@dimension) ||
        object@dimension < 2L || length(object@s0) != 1L ||
        is.na(object@s0) || object@s0 < 1L || object@s0 >= object@dimension) {
      return("An RHS prior requires integers with 1 <= s0 < dim.")
    }
    positive_scalar <- function(value) {
      length(value) == 1L && is.finite(value) && value > 0
    }
    if (!positive_scalar(object@parameter_bound) || !positive_scalar(object@slab)) {
      return("RHS prior 'parameter_bound' and 'slab' must be positive finite scalars.")
    }
    TRUE
  }
)

setMethod("prior_dim", "ELRHSPrior", function(object) object@dimension)

setMethod("show", "ELRHSPrior", function(object) {
  cat("Regularized horseshoe prior\n")
  cat("  dim:", object@dimension, "\n")
  cat("  prior sparsity:", object@s0, "\n")
  cat("  parameter bound:", object@parameter_bound, "\n")
  cat("  slab:", object@slab, "\n")
  invisible(object)
})

#' Prior specification
#'
#' Construct a prior from a multivariate-normal specification or a user-supplied
#' density function for MH and MAMIS, or a box-normalized regularized
#' horseshoe (RHS) prior for HMAMIS. Use `problem_prior()` and
#' `problem_prior<-()` to access this specification in an `ELproblem`.
#'
#' @param mu Mean vector for a multivariate-normal prior.
#' @param Sigma Covariance matrix, or a scalar expanded to a diagonal matrix.
#' @param density Optional function of one numeric parameter vector returning a
#'   density (or unnormalized kernel). When supplied, `dim` is required.
#' @param dim Dimension of a user-supplied or RHS prior.
#' @param log Logical; whether `density` returns a log-density or log-kernel.
#' @param family Use `"rhs"` to select a regularized horseshoe prior.
#' @param s0 An integer prior sparsity guess satisfying `1 <= s0 < dim`.
#'   For a sample of size `n`, HMAMIS resolves the global scale as
#'   `s0 / ((dim - s0) * sqrt(n))`.
#' @param parameter_bound Positive RHS box half-width. HMAMIS inherits the
#'   box from `ELproblem()` (100 by default) unless a legacy domain is requested.
#'   A width explicitly given here is used when there is no explicit model
#'   width; when both are explicit they must match.
#' @param slab Positive RHS slab scale.
#' @return A \code{Prior} or \code{ELRHSPrior} object.
#' @seealso [problem_prior()] and [ELproblem-class].
#' @examples
#' normal_prior <- Prior(mu = c(0, 1), Sigma = diag(2))
#' laplace_prior <- Prior(
#'   density = function(theta) -sum(abs(theta)),
#'   dim = 2,
#'   log = TRUE
#' )
#' rhs_prior <- Prior(family = "rhs", dim = 20, s0 = 4)
#' @md
#' @export
Prior <- function(mu = 0, Sigma = 1, density = NULL, dim = NULL, log = FALSE,
                  family = NULL, s0 = NULL, parameter_bound = 4, slab = 1) {
  if (!is.null(family)) {
    if (!identical(family, "rhs")) {
      stop("[Prior] 'family' must be NULL or 'rhs'.", call. = FALSE)
    }
    if (!missing(mu) || !missing(Sigma) || !is.null(density) || !missing(log)) {
      stop("[Prior] Gaussian and custom density arguments do not apply to RHS.",
           call. = FALSE)
    }
    integer_scalar <- function(value) {
      is.numeric(value) && length(value) == 1L && is.finite(value) &&
        value >= 1 && value <= .Machine$integer.max && value == floor(value)
    }
    if (!integer_scalar(dim) || !integer_scalar(s0) || s0 >= dim) {
      stop("[Prior] RHS requires integers with 1 <= s0 < dim.", call. = FALSE)
    }
    positive_scalar <- function(value) {
      is.numeric(value) && length(value) == 1L && is.finite(value) && value > 0
    }
    if (!positive_scalar(parameter_bound) || !positive_scalar(slab)) {
      stop("[Prior] RHS 'parameter_bound' and 'slab' must be positive finite scalars.",
           call. = FALSE)
    }
    rhs <- new(
      "ELRHSPrior", dimension = as.integer(dim), s0 = as.integer(s0),
      parameter_bound = as.numeric(parameter_bound), slab = as.numeric(slab)
    )
    attr(rhs, "hdel_rhs_bound_explicit") <- !missing(parameter_bound)
    return(rhs)
  }
  if (!is.null(s0) || !missing(parameter_bound) || !missing(slab)) {
    stop("[Prior] 's0', 'parameter_bound', and 'slab' require family = 'rhs'.",
         call. = FALSE)
  }
  if (!is.null(density)) {
    if (!is.function(density))
      stop("[Prior] 'density' must be a function.")
    if (is.null(dim) || length(dim) != 1L || is.na(dim) || dim <= 0 || dim != as.integer(dim))
      stop("[Prior] 'dim' must be one positive integer for a custom prior.")
    if (length(log) != 1L || is.na(log))
      stop("[Prior] 'log' must be TRUE or FALSE.")

    return(new(
      "Prior",
      family = "custom",
      dimension = as.integer(dim),
      density = density,
      log_scale = as.logical(log),
      mu = numeric(0),
      Sigma = matrix(numeric(0), 0L, 0L)
    ))
  }

  if (!is.null(dim))
    stop("[Prior] 'dim' is only used with a custom 'density'.")
  mu <- as.numeric(mu)
  if (length(Sigma) == 1L) Sigma <- diag(Sigma, length(mu))
  Sigma <- as.matrix(Sigma)
  new(
    "Prior",
    family = "gaussian",
    dimension = as.integer(length(mu)),
    density = function(theta) NA_real_,
    log_scale = FALSE,
    mu = mu,
    Sigma = Sigma
  )
}

setMethod("show", "Prior", function(object) {
  cat("Prior", "\n")
  cat("  family:", object@family, "\n")
  cat("  dim   :", object@dimension, "\n")
  invisible(object)
})
