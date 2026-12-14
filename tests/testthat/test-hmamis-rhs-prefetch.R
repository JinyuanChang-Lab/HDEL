test_that("direct RHS prefetch preserves bounds and both weight definitions at capacity", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  # Fill the exact memo using adjacent floats and a point near the RHS boundary.
  x <- matrix(c(.13,-.13,.13+.Machine$double.eps,seq(.20,.65,length.out=10L),
                4-2^-38, .13, 4-2^-38),nrow=1L)
  count <- ncol(x)
  descriptor <- list(schema="STRICT_PRIOR_MATCHED_ACTIVE_T_V1", p=1L, B=4,
    category_weights=c(.05,.95), components=list(list(active=1L, dimension=1L,
      df=7L, location=0, upper_chol=.3)))
  cache <- HDEL:::hmamis_rhs_cache_trial
  query <- HDEL:::hmamis_rhs_query_trial
  attempt <- function(workers, capacity) {
    mem <- cache(.02, capacity=0L, build_workers=workers, fast_queries=TRUE,
      analytic_remainder=TRUE, direct_capacity=capacity, direct_workers=workers)
    b <- HDEL:::hmamis_balance_trial(mem,list(descriptor),x,count,1e-4,
      prepare_cache=TRUE, trace_ratios=TRUE)
    r <- HDEL:::hmamis_reweight_trial(mem,x,rep(-.1,count),b$balance$value,
      HDEL:::.hmamis_coverage_balance_radius(b$balance),threshold=.01)
    list(result=list(balance=b[c("balance","role_lower","role_upper")],
      weights=r[c("weights","logweights","ordinary","eq4_weights","eq4_logweights",
                  "eq4","support","support_certified","selected_log_prior")]),
      work=query(mem,numeric()))
  }
  ref <- attempt(1L,0L)
  expect_identical(ref$result$weights$support,1L)
  expect_true(ref$result$weights$support_certified)
  for (workers in c(1L,2L,4L)) {
    item <- attempt(workers,8L)
    expect_true(identical(item$result,ref$result,num.eq=FALSE))
    expect_equal(item$work$exact_entries,8L)
    expect_gt(item$work$direct_integrations,0)
    expect_lte(item$work$peak_direct_workers,workers)
    if (item$work$peak_direct_workers>1L) {
      expect_gt(item$work$prefetch_reuses,0)
      expect_gt(item$work$prefetched_integrations,0)
    }
  }
})
