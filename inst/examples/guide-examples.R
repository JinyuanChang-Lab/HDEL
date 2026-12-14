# Simulate data for the package guides.
hdel_guide_data <- function(example) {
  example <- match.arg(example, c("mean", "iv", "misspec", "overid", "sparse_iv"))
  switch(
    example,
    mean = {
      n <- 50L
      p <- 100L
      mu <- c(0.45, -0.35, 0.30, numeric(p - 3L))
      sweep(matrix(rnorm(n * p, sd = 0.25), n), 2L, mu, "+")
    },
    iv = {
      n <- 30L
      r <- 40L
      z <- matrix(rnorm(n * (r - 1L)), n)
      U <- cbind(u0 = 1, u1 = z[, 1L])
      V <- cbind(1, z)
      colnames(V) <- paste0("v", seq_len(r) - 1L)
      list(U = U, V = V, y = drop(U %*% c(0.30, -0.35)) + rnorm(n, sd = 0.30))
    },
    misspec = {
      n <- 200L
      r <- 10L
      mu <- c(rep(0.25, r - 1L), 0.85)
      sweep(matrix(rnorm(n * r, sd = 0.45), n), 2L, mu, "+")
    },
    overid = {
      n <- 60L
      p <- 80L
      r <- 120L
      X <- matrix(rnorm(n * r, sd = 0.30), n)
      mu <- c(0.55, -0.45, 0.35, numeric(p - 3L))
      X[, seq_len(p)] <- sweep(X[, seq_len(p)], 2L, mu, "+")
      X
    },
    sparse_iv = {
      n <- 30L
      p <- 50L
      r <- 70L
      U <- matrix(rnorm(n * p), n)
      V <- cbind(U, matrix(rnorm(n * (r - p)), n))
      list(U = U, V = V, y = 0.8 * U[, 2L] + rnorm(n, sd = 0.25))
    }
  )
}
