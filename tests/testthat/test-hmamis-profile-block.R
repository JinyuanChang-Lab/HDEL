test_that("buffered profiles preserve callback and fallback order", {
  draws <- matrix(seq_len(7), nrow=1L)
  make_input <- function(calls, err=Inf) {
    list(anchor=matrix(0,2L,2L), parameter_dimension=1L,
      evaluate=function(x) {
        calls$i <- c(calls$i, as.integer(x))
        if (x==err) stop("callback draw ",x)
        matrix(as.numeric(x),2L,2L)
      })
  }
  answer <- function(x, repaired=FALSE, ok=TRUE) {
    list(certified=ok, log_kernel=-x, gap=0, lower=x, upper=x,
         status=if (ok) "fenchel_gap" else "bad_witness",
         plateau=FALSE,repaired=repaired,
         certificate_scope="supplied_moment_native_outward_interval")
  }
  serial <- function(G, tuning, limit, options) {
    x <- G[1L,1L]
    answer(x,x==2, x!=6)
  }
  process <- function(g, nu, limit, workers) {
    v <- vapply(g,function(x) x[1L,1L],numeric(1))
    list(enabled=TRUE,attempted=v!=3,certified=!v%in%c(2,6),
      plateau=rep(FALSE,length(v)),logK=-v,lower=v,upper=v,gap=0*v,
      status=ifelse(v%in%c(2,6),"bad_witness","fenchel_gap"),
      candidate_workers=2L,proof_workers=2L,candidate_seconds=0,proof_seconds=0)
  }
  calls <- new.env(parent=emptyenv()); calls$i <- integer()
  repairs <- new.env(parent=emptyenv()); repairs$i <- integer()
  repair <- function(G, tuning, limit, options) {
    repairs$i <- c(repairs$i, as.integer(G[1L,1L]))
    serial(G,tuning,limit,options)
  }
  get_block <- function() HDEL:::.hmamis_buffered_proofs(
    list(block_size=3L,planned_workers=2L),new.env(parent=emptyenv()),repair,process)
  run <- HDEL:::.hmamis_profile_batch
  block <- get_block()
  res <- run(make_input(calls),draws[,1L:5L,drop=FALSE],.2,1L,list(),TRUE,serial,block$factory)
  expect_identical(res$logK, -as.numeric(1L:5L))
  expect_identical(res$fallback_count,1L)
  expect_identical(calls$i,1L:5L)
  expect_identical(repairs$i,2L)
  calls$i <- repairs$i <- integer()
  expect_error(run(make_input(calls,7),draws,.2,1L,list(),TRUE,serial,get_block()$factory),
               "draw 6.*bad_witness")
  expect_identical(repairs$i,c(2L,6L))
  expect_error(run(make_input(calls,5),draws,.2,1L,list(),TRUE,serial,get_block()$factory),
               "callback draw 5")
})

test_that("the native profile block matches scalar nonzero and plateau points", {
  skip_if_not(HDEL:::.mamis_reference_blas())
  n <- 24L; r <- 28L
  set.seed(8317L)
  inputs <- lapply(seq_len(9L),function(i) matrix(rnorm(n*r,mean=.11,sd=.23),n,r))
  inputs[[1L]] <- matrix(0,n,r)
  tol <- HDEL:::.hmamis_profile_limit(3L); nu <- .08
  block <- HDEL:::hmamis_profile_block_cpp(inputs,nu,tol,2L)
  skip_if_not(isTRUE(block$enabled))
  calc <- HDEL:::.hmamis_interval_calculator(n)
  for (i in seq_along(inputs)) {
    x <- calc(inputs[[i]],nu,tol,HDEL:::.as_legacy_solver_options(SolverControl()))
    if (isTRUE(block$attempted[i]) && isTRUE(block$certified[i])) {
      expect_identical(block$logK[i],x$log_kernel)
      expect_identical(block$lower[i],x$lower)
      expect_identical(block$upper[i],x$upper)
      expect_identical(block$gap[i],x$gap)
      expect_identical(block$status[i],x$status)
      expect_identical(block$plateau[i],x$plateau)
    }
  }
  expect_true(isTRUE(block$plateau[1L]))
  expect_true(any(block$certified[-1L] & !block$plateau[-1L]))
})
