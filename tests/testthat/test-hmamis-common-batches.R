test_that("HMAMIS learns only from certified, non-final batches in input order", {
  events <- character()
  record <- function(event) events <<- c(events, event)
  counts <- c(2L, 1L, 3L)
  make_draws <- function(stage, count) matrix(stage + seq_len(2L * count) / 100, 2L)
  draw <- function(state, stage, count) {
    record(paste0("draw", stage))
    expect_identical(state, stage - 1L)
    list(draws = make_draws(stage, count), valid = TRUE, proposal = stage)
  }
  broken <- FALSE
  evaluate <- function(x, stage, update) {
    record(paste0("check", stage))
    expect_identical(x, make_draws(stage, counts[stage]))
    expect_identical(update, stage < length(counts))
    list(profile = list(logK = -x[1L, ], max_gap = .0001, plateau_count = 0L,
                        certified = !(broken && stage == 2L), certificate_scope = "test"))
  }
  learn <- function(state, stage, batch, x, evaluated) {
    record(paste0("learn", stage))
    expect_identical(batch$proposal, stage)
    expect_identical(rownames(x), c("a", "b"))
    list(state = stage)
  }
  finish <- function(draws, logK, proposals, counts, history) {
    record("finish")
    expect_identical(proposals, as.list(seq_along(counts)))
    expect_identical(unname(draws), do.call(cbind, Map(make_draws, seq_along(counts), counts)))
    expect_identical(logK, -unname(draws[1L, ]))
    list(sparse = c(0, 0), ordinary_mean = rowMeans(draws), support = integer(),
         ordinary_log_weights = rep(-log(ncol(draws)), ncol(draws)),
         eq4_log_weights = rep(-log(ncol(draws)), ncol(draws)))
  }
  run <- function() HDEL:::.hmamis_run_batches(c(a = 0, b = 0), list(bound = 4), .1,
    list(batch_sizes = counts), 0L, draw, evaluate, learn, finish, FALSE)
  fit <- run()
  expect_identical(events, c("draw1", "check1", "learn1", "draw2", "check2", "learn2",
                            "draw3", "check3", "finish"))
  expect_identical(fit@batch, rep(seq_along(counts), counts))
  events <- character()
  broken <- TRUE
  expect_error(run(), "failed profile certification in batch 2")
  expect_identical(events, c("draw1", "check1", "learn1", "draw2", "check2"))
})

test_that("a short compact fit agrees for the built-in model and callback", {
  set.seed(9167L)
  n <- 6L
  p <- 8L
  U <- matrix(rnorm(n * p, sd = .4), n)
  d <- list(U = U, V = cbind(U, U[, 1:2] + .1),
            y = .6 * U[, 2L] - .45 * U[, 5L])
  a <- Moment(model = "linearIV", x = d)
  b <- Moment(g = function(theta, x) x$V * (x$y - drop(x$U %*% theta)), x = d)
  counts <- c(3L, 4L)
  fit <- function(moment) psolve(ELproblem(moment, parameter_dim = p,
    method = "HMAMIS", tuning = .35,
    prior = Prior(family = "rhs", dim = p, s0 = 2L, parameter_bound = 4.5),
    control = SolverControl(hmamis = list(batch_sizes = counts),
                            parallel = list(workers = 1L))), seed = 6197L)
  x <- fit(a)
  y <- fit(b)
  expect_identical(fit_status(x), "completed")
  expect_identical(fit_status(y), "completed")
  expect_identical(diagnostics(x)$proposal_scope, "compact")
  expect_identical(diagnostics(y)$proposal_scope, "compact")
  expect_true(diagnostics(x)$certified && diagnostics(y)$certified)
  expect_identical(x@batch, rep(seq_along(counts), counts))
  expect_identical(x@batch, y@batch)
  expect_identical(parameter_draws(x), parameter_draws(y))
  expect_identical(coef(x), coef(y))
  expect_identical(selected_parameters(x), selected_parameters(y))
  for (type in c("ordinary", "eq4")) {
    expect_identical(importance_weights(x, type = type, log = TRUE),
                     importance_weights(y, type = type, log = TRUE))
  }
})

