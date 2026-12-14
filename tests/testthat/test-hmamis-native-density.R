test_that("native cache preserves bounds and falls back without loosening the budget", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  make <- function(w) HDEL:::hmamis_rhs_cache_trial(
    tau = 0.001, activation = 2L, build_workers = w,
    fast_queries = TRUE, analytic_remainder = TRUE
  )
  grid <- sqrt(2^-17 * (1 + c(.03, .17, .29, .41)))
  a <- make(1L); b <- make(2L)
  p1 <- HDEL:::hmamis_rhs_prepare_trial(a, rep(grid, 2L))
  p2 <- HDEL:::hmamis_rhs_prepare_trial(b, rep(grid, 2L))
  expect_equal(p1$cells_built, 4L)
  expect_equal(p2$cells_built, p1$cells_built)
  expect_true(p2$peak_build_workers %in% 1:2)
  x <- HDEL:::hmamis_rhs_query_trial(a, grid)
  y <- HDEL:::hmamis_rhs_query_trial(b, -grid)
  expect_identical(x, y)
  exact <- HDEL:::hmamis_rhs_enclosure_trial(grid, tau = 0.001)
  expect_true(all(pmax(exact$lower, x$lower) <= pmin(exact$upper, x$upper)))
  tight <- HDEL:::hmamis_rhs_query_trial(a, c(grid, 0, 4.1), 1e-5)
  expect_identical(tight$route, c(rep("direct_uncertified_cache", 4),
                                "zero_representative", "outside_box"))
  expect_identical(tight$lower[1:4], exact$lower)
  expect_identical(tight$upper[1:4], exact$upper)
})

test_that("uncertain weight decisions fail explicitly", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  d <- matrix(0, 2L, 2L)
  a <- matrix(c(1,0,0,1), 2L, 2L)
  v <- c(0, 0)
  expect_error(HDEL:::hmamis_learning_weights_trial(d, a, v, v, c(1e-8,1e-8)),
               "Soft activity boundary is uncertified")
  expect_error(HDEL:::hmamis_learning_weights_trial(d, a, v, v, c(1e-8,1e-8), "hard", 1L),
               "Hard activity boundary is uncertified")
})

test_that("compact native payloads preserve weights, estimates and certificate guards", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  draws <- rbind(c(.24, .25, .26), c(-.02, 0, .02))
  activity <- rbind(c(.6, .7, .8), c(.4, .3, .2))
  kernel <- c(-1, 0, -2)
  b <- rep(0, 3)
  radius <- rep(1e-13, 3)
  learn <- function(scheme, details) {
    HDEL:::hmamis_learning_weights_trial(draws, activity, kernel, b, radius,
                                        scheme, 1L, details = details)
  }
  for (scheme in c("soft", "hard")) {
    full <- learn(scheme, TRUE)
    compact <- learn(scheme, FALSE)
    expect_identical(compact, lapply(full[names(compact)], function(entry) entry$value))
  }
  reweight <- function(details, threshold = .15) {
    cache <- HDEL:::hmamis_rhs_cache_trial(.001)
    HDEL:::hmamis_reweight_trial(cache, draws, kernel, b, radius, threshold,
                                 details = details)
  }
  for (threshold in c(.15, 1)) {
    full <- reweight(TRUE, threshold)
    compact <- reweight(FALSE, threshold)
    fields <- c("ordinary", "eq4", "logweights", "eq4_logweights")
    expect_identical(compact[fields], lapply(full[fields], function(entry) entry$value))
    expect_identical(compact$support, full$support)
    expect_true(compact$support_certified)
    expect_false(any(c("weights", "eq4_weights", "selected_log_prior") %in% names(compact)))
  }
  uncertain <- matrix(c(1, 0, 0, 1), 2L, 2L)
  for (scheme in c("soft", "hard")) {
    expect_error(
      HDEL:::hmamis_learning_weights_trial(matrix(0, 2L, 2L), uncertain,
        c(0, 0), c(0, 0), c(1e-8, 1e-8), scheme, 1L, details = FALSE),
      "activity boundary is uncertified"
    )
  }
})
