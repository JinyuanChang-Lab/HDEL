test_that("profile adapters isolate statistical differences", {
  control <- SolverControl()
  correct <- HDEL:::.profile_adapter("PG", Penalty())
  misspec <- HDEL:::.profile_adapter("MISSPEC", Penalty())

  expect_identical(correct@model, "correctly_specified")
  expect_identical(correct@stages$estimation$penalty$type, "SCAD")
  expect_identical(misspec@model, "misspecification_compatibility")
  expect_identical(misspec@stages$compatibility$penalty$type, "legacy")
  expect_false(misspec@stages$compatibility$paper_contract_verified)
  expect_false(any(c("control", "tolerance", "step") %in%
                     names(misspec@stages$compatibility)))
  expect_s4_class(control, "SolverControl")
})

test_that("legacy results satisfy the common result contract", {
  fit <- HDEL:::make_ELresult(
    list(
      method = "OPTIM",
      theta = c(1, 0),
      lambda = c(0.1, 0),
      theta_iter = matrix(c(1, 0), ncol = 1),
      val_iter = 1,
      niters = 7L
    ),
    control = SolverControl(),
    adapter = HDEL:::.profile_adapter("OPTIM", Penalty())
  )

  expect_identical(fit_status(fit), "not_assessed")
  expect_true(is.na(fit@converged))
  expect_identical(fit@niter, 7L)
  expect_identical(diagnostics(fit)$contract_version, "1.0")
  expect_identical(diagnostics(fit)$control$accuracy, "balanced")
  expect_identical(diagnostics(fit)$profile$model, "correctly_specified")
})
