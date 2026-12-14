test_that("counts are not truncated or coerced to NA", {
  expect_error(SolverControl(inner = list(max_newton_iterations = 2.5)),
               "max_newton_iterations.*integer")
  expect_error(SolverControl(outer = list(max_inner_evaluations = 2^31)),
               "max_inner_evaluations.*integer")
  expect_error(SolverControl(sampling = list(mh_iterations = 3.1)),
               "mh_iterations.*integer")
  expect_error(SolverControl(sampling = list(initial_batch_size = 1.5)),
               "initial_batch_size.*integer")
  expect_error(SolverControl(sampling = list(burn_in = 2^31)),
               "burn_in.*integer")
  expect_error(SolverControl(outer = list(beta1 = NA_real_)), "beta1")
  expect_error(SolverControl(outer = list(beta1 = "0.9")), "beta1")
  expect_error(SolverControl(inner = list(target_gap = NULL)), "target_gap")
  expect_error(SolverControl(inner = setNames(list(1), NA)), "must be named")
  expect_error(SolverControl(sampling = list(burn_in = 0L, burn_in = 1L)),
               "distinct")
  expect_error(overid_control(simulations = 2^31), "simulations.*integer")
  expect_error(overid_control(root_max_iterations = 1.3),
               "root_max_iterations.*integer")
  expect_error(TuningGrid(npoints = 2^31), "npoints.*integer")
  expect_error(TuningGrid(npoints = 50000L), "too many tuning candidates")
  expect_equal(tuning_values(TuningGrid("B", npoints = 1), 50000L, 50000L,
                             stage = "initial")$nu_rate, log(2.5e9) / 50000)
  expect_identical(overid_control(simulations = 20)$simulations, 20L)
  expect_s4_class(SolverControl(sampling = list(burn_in = 0)), "SolverControl")
  expect_s4_class(SolverControl(hmamis = list(batch_sizes = NULL)),
                  "SolverControlHMAMIS")
})

test_that("bad specifications fail before evaluating moments", {
  calls <- 0L
  moment <- Moment(g = function(theta, x) {
    calls <<- calls + 1L
    sweep(x, 2L, theta, "-")
  }, x = matrix(seq_len(20L) / 20, ncol = 2L))
  grid <- TuningGrid("custom", pi = c(0.05, 0.1), nu = 0.1)
  problem <- ELproblem(moment, parameter_dim = 2, tuning = 0.1, tau = 0.05)
  calls <- 0L

  expect_error(ELproblem(moment, parameter_dim = 2^31), "parameter_dim.*integer")
  expect_error(ELproblem(moment, parameter_dim = 2, tnuing = stop("forced")),
               "Unsupported argument.*tnuing")
  expect_error(ELproblem(moment, parameter_dim = 2, correct_index = 1L),
               "correct_index.*only for MISSPEC")
  expect_error(ELproblem(moment, method = "MISSPEC", parameter_dim = 2,
                         correct_index = c(1.2, 2L)), "unique positive integers")
  expect_error(ELproblem(moment, parameter_dim = 2, penalty = Penalty("L1")),
               "implements only")
  expect_error(psolve(problem, tunning = stop("forced")), "Unsupported argument.*tunning")
  expect_error(psolve(problem, correct_index = 1L), "correct_index.*only for MISSPEC")
  expect_error(psolve(problem, stage_transition = "approximate"),
               "only by the unknown-moment-validity")
  expect_error(psolve(problem, method = "MH", seed = 2^31), "seed.*positive integer")
  expect_error(psolve(problem, method = "MH", tau = 0.1), "not sampling options")
  expect_error(psolve(problem, method = "MAMIS", solveropt = list(K_iter = 50000L, nk0 = 50000L)),
               "MAMIS total batch size")
  expect_error(psolve(problem, solveropt = list(MAX_NT_ITRE = 3L)),
               "Unknown solveropt option.*MAX_NT_ITRE")
  expect_error(psolve(problem, solveropt = list(MAX_NT_ITER = 1.5)),
               "MAX_NT_ITER.*integer")
  expect_error(psolve(problem, solveropt = list(eta = NULL)), "eta.*finite numeric")
  expect_error(psolve(problem, solveropt = list(iter_sl = 10, burn_in = 10)),
               "burn_in must be smaller")
  expect_error(tune(problem, grid, tunning = stop("forced")),
               "Unsupported argument.*tunning")
  expect_error(tune(problem, grid, solveropt = list(iter_sl = 2^31)),
               "iter_sl.*integer")
  expect_error(tune(problem, TuningGrid()), "explicit misspecification")
  expect_identical(calls, 0L)

  legacy <- HDEL:::.as_legacy_solver_options(
    SolverControl(), list(MAX_NT_ITER = 0L, nk_step = 0L, pcg_max = 50L)
  )
  expect_identical(legacy$MAX_NT_ITER, 0L)
  expect_identical(legacy$nk_step, 0L)
  expect_identical(legacy$pcg_max, 50L)
})

test_that("malformed inference and testing arguments do not evaluate moments", {
  calls <- 0L
  moment <- Moment(g = function(theta, x) {
    calls <<- calls + 1L
    cbind(x - theta[1L], x^2 - 1)
  }, x = seq(-1, 1, length.out = 20L))
  problem <- ELproblem(moment, theta0 = c(mu = 0), tuning = 0.1)
  fit <- methods::new(
    "ELresultOPTIM", theta = c(mu = 0), lambda = c(0.1, 0.1),
    method = "PG", niter = 1L, converged = TRUE
  )
  calls <- 0L
  expect_error(infer(fit, problem, zeta = 0.1, index = 2^31), "integer parameter")
  expect_error(infer(fit, problem, zeta = 0.1, xi = 0), "only for misspecification")
  expect_error(infer(fit, problem, zeta = 0.1, misspecification = TRUE),
               "must agree with the fitted result")
  expect_error(infer(fit, problem, zeta = 0.1, solveropt = list(MAX_LS_ITER = 1.5)),
               "MAX_LS_ITER.*integer")
  expect_error(overid_test(fit, problem, J = 1.5), "valid 1-based moment indices")
  expect_error(overid_test(fit, problem, seed = 2^31), "seed.*integer")
  expect_identical(calls, 0L)
})
