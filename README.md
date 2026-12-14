# HDEL: High-Dimensional Empirical Likelihood

HDEL fits empirical likelihood models defined by estimating equations. It
supports penalized point estimation, posterior sampling, confidence intervals,
and tests of over-identifying restrictions.

## Installation

Install from the source archive after setting up an R compiler toolchain, or
use the Windows binary built for 64-bit R 4.1:

```r
install.packages(c("ECOSolveR", "Rcpp", "RcppArmadillo"))
install.packages("HDEL_1.0.0.tar.gz", repos = NULL, type = "source")

# Alternatively, install the Windows binary.
install.packages("HDEL_1.0.0.zip", repos = NULL, type = "win.binary")
library(HDEL)
```

## A high-dimensional mean

There are 50 observations and 100 mean parameters, with one estimating
equation per coordinate. The first three coordinates have nonzero means.

```r
source(system.file("examples", "guide-examples.R", package = "HDEL"))
X <- hdel_guide_data("mean")

model <- Moment(model = "mean", x = list(X = X))
problem <- ELproblem(
  model, parameter_dim = ncol(X), method = "PG",
  tuning = 0.04, tau = 0.06
)
fit <- psolve(problem)
ci <- infer(fit, problem, index = 1:3, zeta = 0.05)

head(coef(fit), 3)
fit_status(ci)
if (identical(fit_status(ci), "completed")) confint(ci)
```

Example output:

| Coordinate | True mean | Penalized estimate | 95% marginal interval |
| --- | ---: | ---: | :--- |
| 1 | 0.45 | 0.400 | [0.375, 0.480] |
| 2 | -0.35 | -0.306 | [-0.424, -0.268] |
| 3 | 0.30 | 0.235 | [0.206, 0.352] |

The interval is centered at a projected refit, not the penalized estimate.
The numbers vary with the simulated data. If the interval calculation does
not complete, use `diagnostics(ci)` to inspect the failure before interpreting
any interval endpoints.

## Guides

- `vignette("introduction", package = "HDEL")`: define moments with a built-in
  model, a formula, or a function.
- `vignette("estimation-methods", package = "HDEL")`: fit and tune penalized
  models, allow for invalid moments, or sample with MH, MAMIS, and HMAMIS.
- `vignette("inference-and-overidentification", package = "HDEL")`: construct
  marginal confidence intervals and test over-identifying restrictions.
