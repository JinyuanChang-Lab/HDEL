
test_that("parent9 encloses the six-dimensional reference and falls back when needed", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  set.seed(815L)
  design <- matrix(rnorm(12L * 14L, sd = .3), nrow = 12L)
  response <- design[, 2L] - .2 * design[, 3L] + rnorm(12L, sd = .2)
  reference <- hmamis_test_reference()
  context <- reference$.hmamis_reference_proposal_context(
    design, design, response, .15, "linear", list(s0 = 3L, slab = 1, bound = 4),
    c(3L, 3L), scheme = "soft")
  q <- reference$.hmamis_reference_proposal_prepare(context, 1L)$exported
  x <- cbind(0, matrix(rnorm(14L * 5L, sd = .15), 14L))
  x[1L, 6L] <- 3.95
  x <- x[, c(1L, 2L, 6L), drop = FALSE]
  evaluate <- function(proposal, draws, parent9) {
    cache <- HDEL:::hmamis_rhs_cache_trial(.001, capacity = 0L)
    HDEL:::hmamis_balance_trial(cache, list(proposal), draws, ncol(draws), 6.25e-6,
      prepare_cache = FALSE, trace_ratios = TRUE, parent9 = parent9)
  }
  legacy <- evaluate(q, x, FALSE)
  fast <- evaluate(q, x, TRUE)
  overlaps <- function(lo, hi, ref_lo, ref_hi) {
    all(pmax(lo, ref_lo) <= pmin(hi, ref_hi))
  }
  expect_gt(fast$coverage$parent9_points, 0)
  expect_gt(fast$coverage$fallback[["distance"]], 0)
  expect_equal(fast$coverage$parent9_points + fast$coverage$legacy6_points, ncol(x))
  for (name in c("coverage", "role")) {
    lower <- paste0(name, "_lower")
    upper <- paste0(name, "_upper")
    expect_true(overlaps(fast[[lower]], fast[[upper]], legacy[[lower]], legacy[[upper]]))
  }
  expect_true(overlaps(fast$balance$lower, fast$balance$upper,
                       legacy$balance$lower, legacy$balance$upper))

  q$dictionary_metadata$source_location9[[1L]] <- .1
  fallback <- evaluate(q, x[, 2L, drop = FALSE], TRUE)
  expect_equal(fallback$coverage$fallback[["metadata"]], 1)
  expect_equal(fallback$balance$value, legacy$balance$value[2L], tolerance = 1e-13)
  expect_identical(drop(fallback$coverage_lower), legacy$coverage_lower[, 2L])
  expect_identical(drop(fallback$coverage_upper), legacy$coverage_upper[, 2L])
})

test_that("parent9 retries a boundary enclosure at the unchanged nominal budget", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  calls <- logical()
  local_mocked_bindings(
    hmamis_balance_trial = function(handle, proposals, draws, counts, tolerance, parent9) {
      calls <<- c(calls, parent9)
      radius <- if (parent9) tolerance - 2^-66 else 2^-40
      expect_lte(radius, tolerance)
      list(balance = list(value = c(0, 0), lower = rep(-radius, 2L),
                          upper = rep(radius, 2L)),
           coverage = list(parent9_points = if (parent9) 2L else 0L, fallback = integer()),
           peak_build_workers = 1L, mixture_seconds = 0, elapsed_seconds = 0)
    },
    .package = "HDEL"
  )
  draw <- matrix(c(.7, .8), nrow = 1L)
  ctx <- list(rhs = HDEL:::hmamis_rhs_cache_trial(.001))
  activity <- matrix(.8, nrow = 1L, ncol = 2L)
  for (threshold in list(numeric(), .5)) {
    calls <- logical()
    actual <- HDEL:::.hmamis_coverage_weights(
      ctx, list(list()), draw, 2L, c(-1, -2), stage = 1L,
      threshold = threshold, activity = activity, J = 1L
    )
    expect_identical(calls, c(TRUE, FALSE))
    expect_identical(actual$receipt$coverage$requested, "parent9")
    expect_match(actual$receipt$coverage$weight_retry$reason, "Outward-rounded")
    expect_equal(actual$receipt$density_tolerance, 1e-4)
    expect_lt(actual$receipt$max_balance_radius, actual$receipt$density_tolerance)
  }
})

test_that("unrelated HMAMIS kernel errors are not recast as coverage fallback", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  calls <- logical()
  local_mocked_bindings(
    hmamis_balance_trial = function(handle, proposals, draws, counts, tolerance, parent9) {
      calls <<- c(calls, parent9)
      list(balance = list(value = 0, lower = 0, upper = 0),
           coverage = list(parent9_points = 1L))
    },
    .package = "HDEL"
  )
  expect_error(
    HDEL:::.hmamis_coverage_weights(list(), list(list()), matrix(.7), 1L, 1,
                              stage = 1L, activity = matrix(.8), J = 1L),
    "Invalid certified kernel or balance input"
  )
  expect_identical(calls, TRUE)
})
