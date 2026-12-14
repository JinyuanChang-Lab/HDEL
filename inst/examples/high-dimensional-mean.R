library(HDEL)

source(system.file("examples", "guide-examples.R", package = "HDEL"))
X <- hdel_guide_data("mean")

moment <- Moment(model = "mean", x = list(X = X))
problem <- ELproblem(moment, parameter_dim = ncol(X), method = "PG",
                     tuning = 0.04, tau = 0.06)
fit <- psolve(problem)
print(fit_status(fit))
print(head(coef(fit)))

ci <- infer(fit, problem, index = 1:3, zeta = 0.05)
print(confint(ci))
