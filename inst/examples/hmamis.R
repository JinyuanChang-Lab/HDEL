# Sparse linear IV workflow.
library(HDEL)
source(system.file("examples", "guide-examples.R", package = "HDEL"))
d <- hdel_guide_data("sparse_iv")
p <- ncol(d$U)
moment <- Moment(model = "linearIV", x = d)
problem <- ELproblem(
  moment,
  parameter_dim = p,
  method = "HMAMIS",
  tuning = 0.075,
  prior = Prior(family = "rhs", dim = p, s0 = 2L),
  control = SolverControl(hmamis = list(
    batch_sizes = rep(100L, 8L), support_threshold = 0.05
  ))
)
fit <- psolve(problem)
print(fit_status(fit))
print(c(sparse = unname(coef(fit)[2L]),
        ordinary = unname(coef(fit, type = "ordinary")[2L])))
print(selected_parameters(fit))

# Compute posterior quantities without refitting.
draws <- parameter_draws(fit)
w <- importance_weights(fit, type = "ordinary")
sum(w[draws[2L, ] > 0])
