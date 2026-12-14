test_that("resident quadrature factors give exactly the same direct enclosures", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  tau <- .0003
  # Exercise lattice activation, cutoff neighbors, and direct fallback.
  x <- c(seq(.00035,.15,length.out=16L),tau*exp(5) * c(1-2^-51,1+2^-51),
         4-2^-38, 2^-54, 2^-65, -.15, 0, 4+2^-30)
  create <- HDEL:::hmamis_rhs_cache_trial
  direct <- HDEL:::hmamis_rhs_enclosure_trial
  query <- HDEL:::hmamis_rhs_query_trial
  handle <- create(tau, capacity=0L, direct_capacity=32L, fast_queries=TRUE)
  a <- direct(x,tau)
  b <- query(handle,x)
  expect_true(identical(a$lower,b$lower,num.eq=FALSE))
  expect_true(identical(a$upper,b$upper,num.eq=FALSE))
  expect_equal(b$density_node_reuses,4)
  expect_true(b$exact_reuses>=1)
  expect_identical(b$route[c(23L,24L)],c("zero_representative","outside_box"))
})

test_that("the indexed cache keeps visit, boundary and interpolation decisions", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  g <- sqrt(2^-17 * (1+c(.03,.17,.29,.41)))
  boundary <- sqrt(2^-16)
  cache <- HDEL:::hmamis_rhs_cache_trial(.001, activation=2L, build_workers=1L,
                                       fast_queries=TRUE, analytic_remainder=TRUE)
  built <- HDEL:::hmamis_rhs_prepare_trial(cache,rep(g,2L))
  ans <- HDEL:::hmamis_rhs_query_trial(cache,c(g,boundary))
  expect_equal(built$cells_built,4L)
  expect_identical(ans$route,c(rep("cache",4L),"direct_uncovered"))
  expect_equal(ans$total_cells,4L)
})
