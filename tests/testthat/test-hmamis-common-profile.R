test_that("both Moment forms produce exactly the same common HMAMIS profile", {
  set.seed(7057L)
  n <- 24L; p <- 30L; r <- 44L
  U <- matrix(rnorm(n*p,sd=.4),n)
  V <- cbind(U,matrix(rnorm(n*(r-p),sd=.3),n))
  colnames(V) <- paste0("g",seq_len(r))
  V[,7L] <- V[,6L]+1e-8*V[,7L]
  start <- replace(numeric(p),2L,.15)
  draws <- cbind(start,numeric(p),replace(numeric(p),5L,1.5))
  opts <- HDEL:::.as_legacy_solver_options(SolverControl(),list())
  for (model in c("linearIV","logisticIV")) {
    binary <- model=="logisticIV"
    eta <- .7*U[,2L]-.5*U[,5L]+rnorm(n,sd=.25)
    d <- list(U=U,V=V,y=if(binary) as.numeric(eta>0) else eta)
    a <- Moment(model=model,x=d)
    b <- Moment(g=function(theta,x) {
      predictor <- drop(x$U%*%theta)
      mu <- if (binary) stats::plogis(predictor) else predictor
      x$V*(x$y-mu)
    },x=d)
    I <- HDEL:::.hmamis_moment_input(a@moment_fun,start)
    J <- HDEL:::.hmamis_moment_input(b@moment_fun,start)
    expect_identical(I$anchor,J$anchor)
    expect_identical(colnames(I$anchor),colnames(V))
    for (j in seq_len(ncol(draws))) {
      expect_identical(I$evaluate(draws[,j]),J$evaluate(draws[,j]))
    }
    before <- .Random.seed
    for (stage in c(1L,6L)) {
      x <- HDEL:::.hmamis_profile_batch(I,draws,.12,stage,opts,details=TRUE)
      y <- HDEL:::.hmamis_profile_batch(J,draws,.12,stage,opts,details=TRUE)
      expect_identical(x,y)
      expect_true(all(x$certified & x$gap<=x$limit))
      expect_identical(x$limit,if(stage==1L) .01 else .01/16)
      values <- lapply(seq_len(ncol(draws)),function(i)
        HDEL:::hmamis_profile_cpp(I$evaluate(draws[,i]),.12,x$limit,opts))
      expect_identical(x$logK,vapply(values,function(z) z$log_kernel,0.0))
      expect_identical(x$gap,vapply(values,function(z) z$gap,0.0))
      expect_identical(HDEL:::.hmamis_profile_batch(I,draws,.12,stage,opts),
                       x[c("logK","max_gap","plateau_count","certificate_scope")])
    }
    expect_identical(.Random.seed,before)
  }
})

test_that("the shared HMAMIS input and proof reject invalid or unverified values", {
  input <- HDEL:::.hmamis_moment_input
  batch <- HDEL:::.hmamis_profile_batch
  expect_error(input(function(t) 1:4,0),"finite real numeric moment matrix")
  expect_error(input(function(t) matrix(1+1i,3,2),0),"finite real numeric moment matrix")
  expect_error(input(function(t) matrix(Inf,3,2),0),"finite real numeric moment matrix")
  a <- input(function(t) matrix(0,3,if(t==0) 2 else 1),0)
  expect_error(a$evaluate(1),"fixed dimensions")
  expect_error(batch(a,matrix(0,2,1),.1,1L,list()),"Invalid parameter draws")
  expect_error(batch(a,matrix(0,1,1),.1,0L,list()),"stage")

  a <- input(function(t) matrix(t,3,2),0)
  count <- 0L
  local_mocked_bindings(hmamis_profile_cpp=function(G,nu,limit,options) {
    count <<- count+1L
    list(certified=count==1L,log_kernel=0,gap=0,lower=0,upper=0,
         plateau=TRUE,status="uncertified_test",certificate_scope="test_scope")
  }, .package="HDEL")
  expect_error(batch(a,matrix(c(0,.1,.2),1,3),.1,3L,list()),
               "batch 3, draw 2 .uncertified_test.")
  expect_identical(count,2L)
})
