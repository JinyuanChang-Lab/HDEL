
setClassUnion("numericalORNULL",c("numeric","NULL"))
setClassUnion("functionORNULL",c("function","NULL"))
setClassUnion("gfun",c("list","formula","functionORNULL"))
setClassUnion("ELdata",c("environment","numeric", "list"))


#' The Moment Class
#'
#' This S4 class represents a model defined by general estimating equations.
#' It stores the original specification, the data, and an internally constructed
#' function that returns the observation-by-equation moment matrix.
#'
#' A regression formula and an optional one-sided instrument formula use
#' the same complete rows. Offsets are subtracted from the response.
#' Coefficients named exactly as the design columns are matched by name;
#' other labels are interpreted in design-column order.
#'
#' A list of formulas defines one estimating equation per list element. Each
#' formula is evaluated as its left-hand side minus its right-hand side over all
#' observations. Symbols found in the formulas but not in `data` are interpreted
#' as parameter names, in first-appearance order when no names are supplied.
#' Explicit names in `ELproblem()` may give these parameters in a different order.
#'
#' For regression, `Moment(model = ..., x = list(U = U, V = V, y = y))`
#' supports `"linear"`, `"logistic"`, `"linearIV"`, and `"logisticIV"`.
#' The non-IV models use `V = U`; the IV models take an instrument matrix `V`.
#' The logistic response must contain zeros and ones.
#'
#' For a multivariate mean, use `Moment(model = "mean", x = list(X = X))`.
#' `X` is a finite numeric matrix with observations in rows and variables in
#' columns. The moment matrix subtracts each parameter from its corresponding
#' column, so parameter order follows `X` and the number of moments equals
#' the number of parameters. In `ELproblem()`, use `parameter_dim = ncol(X)`
#' for a zero start, or supply `theta0` in column order.
#'
#' @slot g A user-specified moment condition function or formula, stored as a `gfun` object.
#' @slot x Additional regressors or instrument variables. Can be a formula, matrix, or `NULL`.
#' @slot data A dataset in the form of an `ELdata` object, typically a `data.frame` or `environment`.
#' @slot moment_fun (Internal) A compiled or evaluated function derived from \code{g}, used for computation. Defaults to `NULL` until constructed.
#'
#'
#' @seealso \code{\link{ELproblem}}
#'
#' @examples
#' X <- matrix(rnorm(10L * 20L), nrow = 10L)
#' means <- Moment(model = "mean", x = list(X = X))
#' ELproblem(means, parameter_dim = ncol(X), method = "PG", tuning = 0.1, tau = 0.1)
#'
#' \dontrun{
#' x <- rnorm(100)
#' g <- function(theta, x) {
#'   cbind(x - theta[1], (x - theta[1])^2 - theta[2])
#' }
#' model <- Moment(g = g, x = x)
#'
#' dat <- data.frame(y = seq_len(10L), d = 2:11, z1 = rep(c(1, -1), 5L))
#' equations <- list(z1 * y ~ z1 * d * beta)
#' formula_list_model <- Moment(g = equations, data = dat)
#' formula_list_model@moment_fun(c(beta = 0.5))
#' }
#'
#' @md
#' @export
Moment <- setClass(
  "Moment",
  slots = list(
    g          = "gfun",
    x          = "ANY",
    data       = "ELdata",
    moment_fun = "functionORNULL"
  ),
  prototype = list(
    g          = NULL,
    x          = NULL,
    data       = parent.frame(),
    moment_fun = NULL
  )
)

setMethod("initialize", "Moment", function(.Object, ..., g = NULL, x = NULL,
                                             data = parent.frame(), model = NULL) {
  extra <- list(...)
  if ("moment_fun" %in% names(extra)) {
    stop("[Moment: initialization error] The 'moment_fun' slot is set internally and should not be provided by the user.")
  }
  if (!is.null(model)) {
    if (!is.null(g) || !missing(data)) {
      stop("A structured Moment uses 'model' and 'x'.", call. = FALSE)
    }
    x <- .builtin_moment_data(model, x)
    g <- if (model == "mean") .mean_moment_values else .builtin_moment_values
    data <- list()
  }
  if (!is.list(data) & !is.environment(data) & !is.function(g))
    stop("'data' must be a list or an environment")

  self <- .Object

  if (is.function(g)) {
    if (is.null(x))
      stop("[Moment] When g is a function, 'x' data must be provided.")


    self@moment_fun <- function(theta) g(theta, self@x)

  } else if (is.list(g) && all(sapply(g, inherits, "formula"))) {

    if (length(g) == 0L)
      stop("[Moment] A formula list must contain at least one estimating equation.")
    if (!is.data.frame(data))
      stop("[Moment] A formula-list g requires data in the form of a data.frame.")
    if (nrow(data) == 0L)
      stop("[Moment] A formula-list g requires at least one observation.")

    default_names <- .formula_list_names(g, data)
    formula_fun <- gform_to_function(g, default_names)

    self@moment_fun <- function(theta) formula_fun(theta, self@data)

  } else if (inherits(g, "formula")) {

    if (!is.data.frame(data))
      stop("[Moment] A formula-type g requires data in the form of a data.frame.")

    design <- .regression_formula_design(g, x, data)
    X <- design$X
    Z <- design$Z
    y <- design$y
    rm(design)
    default_names <- colnames(X)

    self@moment_fun <- function(theta) .regression_formula_moments(theta, X, Z, y, default_names)

  } else {
    stop("[Moment] 'g' must be a function, a list of formulas, or a single formula.")
  }

  self@g      <- g
  self@x      <- x
  self@data   <- data
  # Preserve identity through serialization without storing RNG state or paths.
  attr(self@moment_fun, "hdel_model_id") <- basename(tempfile("hdel-moment-"))

  callNextMethod(self, ...)
})

.mean_moment_data <- function(x) {
  if (!is.list(x) || !identical(names(x), "X")) {
    stop("A mean Moment requires x = list(X = X).", call. = FALSE)
  }
  X <- x$X
  if (!is.matrix(X) || !is.numeric(X) || is.complex(X) ||
      nrow(X) < 2L || ncol(X) < 1L || any(!is.finite(X))) {
    stop("'X' must be a finite numeric matrix with at least two rows and one column.",
         call. = FALSE)
  }
  storage.mode(X) <- "double"
  structure(list(X = X), class = "HDELMeanMomentData")
}

.mean_moment_values <- function(theta, x) {
  # Native solvers can pass a column matrix instead of a vector.
  column <- is.matrix(theta) && ncol(theta) == 1L
  if (!is.numeric(theta) || is.complex(theta) || (!is.null(dim(theta)) && !column) ||
      length(theta) != ncol(x$X) || any(!is.finite(theta))) {
    stop("'theta' must be a finite numeric vector with one entry per column of X.",
         call. = FALSE)
  }
  sweep(x$X, 2L, as.vector(theta), "-", check.margin = FALSE)
}

setValidity("Moment", function(object) {
  if (is.null(object@moment_fun))
    return("'moment_fun' has not been successfully generated yet.")
  TRUE
})

#' @rdname Moment-class
#' @param object A `Moment` object.
setMethod("show", "Moment", function(object) {
  cat("An object of class 'Moment'\n")

  gtype <- if (is.function(object@g)) {
    "function"
  } else if (inherits(object@g, "formula")) {
    "formula"
  } else if (is.list(object@g) && all(sapply(object@g, inherits, "formula"))) {
    "list of formulas"
  } else {
    "unknown"
  }
  cat("- g type        :", gtype, "\n")

  x_summary <- if (is.null(object@x)) {
    "NULL"
  } else if (inherits(object@x, "formula")) {
    deparse(object@x)
  } else {
    paste0("Provided (class: ", class(object@x)[1], ")")
  }
  cat("- x             :", x_summary, "\n")


  data_desc <- if (is.data.frame(object@data)) {
    paste("data.frame with", nrow(object@data), "rows and", ncol(object@data), "columns")
  } else if (is.environment(object@data)) {
    "environment"
  } else {
    class(object@data)[1]
  }
  cat("- data          :", data_desc, "\n")

  cat("- moment_fun    :", if (is.null(object@moment_fun)) "not initialized\n" else "initialized\n")
})







.auto_name_theta <- function(theta, default_names) {
  if (is.null(names(theta)) || any(names(theta) == "")) {
    if (length(theta) != length(default_names))
      stop("The length of theta0 does not match the number of parameters required by the model.")
    names(theta) <- default_names
  }
  theta
}
.formula_list_names <- function(g, data) {
  setdiff(unique(unlist(lapply(g, all.vars))), names(data))
}

.is_formula_moment <- function(moment) {
  inherits(moment@g, "formula") || is.list(moment@g)
}

.matching_theta_names <- function(labels, expected) {
  !is.null(labels) && !is.null(expected) && length(labels) == length(expected) &&
    !anyNA(labels) && !anyDuplicated(labels) && setequal(labels, expected)
}

.order_named_theta <- function(theta, labels) {
  if (.matching_theta_names(names(theta), labels)) theta[labels] else theta
}

.problem_moment_fun <- function(problem) {
  fun <- problem@moment@moment_fun
  if (!.is_formula_moment(problem@moment) || is.null(fun)) return(fun)
  labels <- names(problem@theta0)
  # Restore formula names in the order used by the native solver.
  function(theta) fun(stats::setNames(.order_named_theta(theta, labels), labels))
}

.regression_formula_design <- function(g, x, data) {
  if (length(g) != 3L)
    stop("[Moment] A regression formula must have a response.", call. = FALSE)
  if (!is.null(x) && (!inherits(x, "formula") || length(x) != 2L))
    stop("[Moment] 'x' must be a one-sided instrument formula or NULL.", call. = FALSE)
  mf <- model.frame(g, data, na.action = stats::na.pass)
  zf <- if (is.null(x)) NULL else model.frame(x, data, na.action = stats::na.pass)
  if (!is.null(zf) && !identical(row.names(mf), row.names(zf)))
    stop("[Moment] Regression and instrument formulas must use the same data rows.",
         call. = FALSE)
  keep <- if (is.null(zf)) stats::complete.cases(mf) else stats::complete.cases(mf, zf)
  if (!any(keep))
    stop("[Moment] No complete observations remain for the regression and instruments.",
         call. = FALSE)
  y <- model.response(mf)
  if (!is.numeric(y) || !is.null(dim(y)))
    stop("[Moment] The regression formula requires a numeric vector response.", call. = FALSE)
  off <- stats::model.offset(mf)
  if (!is.null(off)) y <- y - off
  # Apply a common row mask so observations and instruments stay aligned.
  X <- model.matrix(attr(mf, "terms"), mf[keep, , drop = FALSE])
  Z <- if (is.null(zf)) X else model.matrix(attr(zf, "terms"), zf[keep, , drop = FALSE])
  y <- y[keep]
  if (!all(is.finite(X)) || !all(is.finite(Z)) || !all(is.finite(y)))
    stop("[Moment] The regression response, offset and designs must be finite.", call. = FALSE)
  list(X = X, Z = Z, y = y)
}

.regression_formula_moments <- function(theta, X, Z, y, default_names) {
  theta <- .order_named_theta(theta, default_names)
  (y - drop(X %*% theta)) * Z
}

gform_to_function <- function(gform, theta_names) {
  if (any(lengths(gform) != 3L))
    stop("[Moment] Each formula-list equation must be a two-sided formula.",
         call. = FALSE)
  m <- length(gform)
  lhs_list <- lapply(gform, function(f) f[[2]])
  rhs_list <- lapply(gform, function(f) f[[3]])
  formula_envs <- lapply(gform, function(f) {
    formula_env <- environment(f)
    if (is.null(formula_env)) parent.frame() else formula_env
  })

  g_fun <- function(theta, data) {
    if (!is.numeric(theta))
      stop("[Moment] 'theta' must be a numeric vector for a formula-list g.")
    if (length(theta) != length(theta_names)) {
      stop(
        "[Moment] The length of 'theta' does not match the parameters inferred from the formula list."
      )
    }

    theta_labels <- names(theta)
    if (length(theta_names) > 0L) {
      if (is.null(theta_labels) || all(theta_labels == "")) {
        names(theta) <- theta_names
      } else {
        if (any(theta_labels == "") || anyDuplicated(theta_labels) ||
            !setequal(theta_labels, theta_names)) {
          stop(
            "[Moment] Named 'theta' must contain each parameter inferred from the formula list exactly once."
          )
        }
        theta <- theta[theta_names]
      }
    }

    n <- nrow(data)
    data_values <- as.list(data)
    theta_values <- as.list(theta)

    result <- vapply(seq_len(m), function(i) {
      eval_env <- list2env(
        c(data_values, theta_values),
        parent = formula_envs[[i]]
      )
      lhs_val <- eval(lhs_list[[i]], envir = eval_env)
      rhs_val <- eval(rhs_list[[i]], envir = eval_env)

      if (!is.numeric(lhs_val) || !is.numeric(rhs_val)) {
        stop("[Moment] Each formula-list equation must evaluate to numeric values.")
      }
      if (!(length(lhs_val) %in% c(1L, n)) ||
          !(length(rhs_val) %in% c(1L, n))) {
        stop(
          "[Moment] Each side of a formula-list equation must have length one or the number of observations."
        )
      }

      value <- lhs_val - rhs_val
      if (length(value) == 1L)
        value <- rep(value, n)
      as.numeric(value)
    }, numeric(n))

    matrix(result, nrow = n, ncol = m)
  }

  g_fun
}
