test_that("independent generic RHS integrals preserve density and activity", {
  one <- function(x, w, information = 20) HDEL:::hmamis_rhs_log_density_cpp(
    x, 0.003, 1, 4, -0.001, information = information, workers = w
  )
  x <- c(0, seq(-3.9, 3.9, length.out = 128L), 4, -4.1, 1e-102)
  serial <- one(x, 1L)
  for (w in c(2L, 4L)) {
    threaded <- one(x, w)
    expect_true(attr(threaded, "rhs_workers_used", exact = TRUE) %in% seq_len(w))
    attr(threaded, "rhs_workers_used") <- NULL
    expect_true(identical(serial, threaded, num.eq = FALSE))
    expect_error(one(c(x, NA_real_, Inf), w), "Non-finite HMAMIS density argument.")
    expect_null(attr(one(as.numeric(seq_len(10L)), w, 0), "activity", exact = TRUE))
  }
})

test_that("compact HMAMIS does not reorder its callbacks or sampling", {
  set.seed(49433L)
  p <- 12L
  n <- 18L
  V <- matrix(rnorm(n * p, sd = 0.4), n, p)
  data <- list(V = V, y = drop(V[, 1:2, drop = FALSE] %*% c(0.45, -0.4)))
  receipt <- new.env(parent = emptyenv())
  receipt$values <- list()
  moment <- Moment(g = function(theta, data) {
    z <- runif(1, -1e-6, 1e-6)
    receipt$values[[length(receipt$values) + 1L]] <- c(theta[1L], z)
    data$V * (data$y - drop(data$V %*% theta) + z)
  }, x = data)
  problem <- ELproblem(moment, parameter_dim = p, method = "HMAMIS", tuning = 0.35,
                        prior = Prior(family = "rhs", dim = p, s0 = 3L, parameter_bound = 4.5))
  counts <- c(6L, 8L)
  run <- function(w) {
    receipt$values <- list()
    set.seed(49439L)
    control <- SolverControl(hmamis = list(batch_sizes = counts),
                             parallel = list(workers = w))
    fit <- psolve(problem, control = control)
    timing <- diagnostics(fit)$rhs_execution
    fit@diagnostics$rhs_execution <- NULL
    list(signature = list(fit = fit, calls = receipt$values, state = .Random.seed),
         execution = timing)
  }
  reference <- run(1L)
  two <- run(2L)
  automatic <- run("auto")
  expect_identical(fit_status(reference$signature$fit), "completed")
  expect_true(identical(reference$signature, two$signature, num.eq = FALSE))
  expect_true(identical(reference$signature, automatic$signature, num.eq = FALSE))
  expect_true(all(vapply(automatic$execution, function(x) x$used_workers == 1L, logical(1))))
})
