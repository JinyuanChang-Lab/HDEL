test_that("wide native mixtures and both weight vectors agree with a log-scale reference", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  B <- 100
  tau <- 2 / (14 * sqrt(10))
  prior <- list(bound = B, slab = 1, tau = tau, normalizer = 1)
  x <- rbind(c(38, 50, 87.5, 99, -99), c(-.2, .6, 1, .5, .1))
  rhs <- HDEL:::.hmamis_rhs_log_density(x, prior)
  location <- B * atanh(99 / B)
  pack <- function(index, mean, scale) list(
    schema = "STRICT_PRIOR_MATCHED_ACTIVE_T_V1", p = 2L, B = B,
    category_weights = c(.125, .875),
    components = list(list(active = index, dimension = 1L, df = 7L,
                           location = mean, upper_chol = scale))
  )
  proposals <- list(pack(1L, location, .8), pack(2L, .5, .4))
  counts <- c(2L, 3L)
  tol <- 5e-5
  kernel <- c(-.2, -.1, 0, -.3, -.5)

  log_sum <- function(v) {
    m <- max(v)
    m + log(sum(exp(v - m)))
  }
  one_ratio <- function(j, loc, scale) {
    theta <- x[j, ]
    latent <- B * atanh(theta / B)
    student <- stats::dt((latent - loc) / scale, df = 7, log = TRUE) -
      log(scale) - log1p(-(theta / B)^2) - rhs[j, ]
    vapply(student, function(log_t) log_sum(c(log(.125), log(.875) + log_t)), 0)
  }
  balance <- apply(rbind(log(2 / 5) + one_ratio(1L, location, .8),
                        log(3 / 5) + one_ratio(2L, .5, .4)), 2L, log_sum)
  raw <- kernel - balance
  ordinary_log <- raw - log_sum(raw)
  ordinary <- exp(ordinary_log)
  support <- which(abs(drop(x %*% ordinary)) > .25)
  expect_identical(support, 1L)
  raw4 <- raw - colSums(rhs[support, , drop = FALSE])
  eq4_log <- raw4 - log_sum(raw4)
  eq4 <- exp(eq4_log)

  for (cache in c(FALSE, TRUE)) {
    h <- HDEL:::hmamis_rhs_cache_trial(tau, bound = B, capacity = if (cache) 640L else 0L,
      activation = 2L, fast_queries = cache, analytic_remainder = cache,
      direct_capacity = if (cache) 128L else 0L)
    native <- HDEL:::hmamis_balance_trial(h, proposals, x, counts, tol, prepare_cache = cache)
    expect_true(native$log_scale)
    expect_lt(max(abs(native$balance$value - balance)), 1e-9)
    weights <- HDEL:::hmamis_reweight_trial(h, x, kernel, native$balance$value,
      HDEL:::.hmamis_coverage_balance_radius(native$balance), .25, weight_tolerance = tol)
    expect_true(weights$support_certified)
    expect_identical(unname(weights$support), support)
    expect_lt(max(abs(weights$logweights$value - ordinary_log)), 1e-9)
    expect_lt(max(abs(weights$eq4_logweights$value - eq4_log)), 1e-9)
    expect_lt(max(abs(weights$weights$value - ordinary)), 1e-9)
    expect_lt(max(abs(weights$eq4_weights$value - eq4)), 1e-9)
    expect_lt(max(abs(weights$eq4$value[support] - drop(x[support, ] %*% eq4))), 1e-8)
  }
})
