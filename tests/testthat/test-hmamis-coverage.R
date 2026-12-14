test_that("structured moments retain the raw design for native certification", {
  U <- matrix(seq_len(48), nrow = 4) / 50
  V <- cbind(U, U^2)
  y <- c(0, 1, 1, 0)
  theta <- rep(0.1, 12)
  model <- Moment(model = "logisticIV", x = list(U = U, V = V, y = y))
  expected <- V * (y - stats::plogis(drop(U %*% theta)))
  expect_identical(model@x$model, "logisticIV")
  expect_equal(model@moment_fun(theta), expected)
  expect_error(Moment(model = "logistic", x = list(U = U, y = y + 1)), "binary")
  expect_error(Moment(model = "linearIV", x = list(U = U, y = y)), "row-aligned")
  expect_error(SolverControl(hmamis = list(hard_pilot = "empty_parent")),
               "hard_pilot.*no longer supported")
  old_default <- SolverControl(hmamis = list(scheme = "hard", hard_pilot = "fixed_j"))
  expect_false("hard_pilot" %in% names(old_default@hmamis))
})

test_that("HMAMIS rejects sampling bounds instead of ignoring them", {
  U <- matrix(seq_len(48), nrow = 4) / 50
  y <- U[, 1L]
  for (m in list(Moment(model = "linear", x = list(U = U, y = y)),
                 Moment(g = function(theta, x) x$U * (x$y - drop(x$U %*% theta)),
                        x = list(U = U, y = y)))) {
    p <- ELproblem(m, parameter_dim = 12L, method = "HMAMIS", tuning = .2,
                   prior = Prior(family = "rhs", dim = 12L, s0 = 2L))
    expect_error(psolve(p, control = SolverControl(
      sampling = list(bounds = c(-1, 1)), hmamis = list(batch_sizes = c(3L, 4L))
    ), seed = 721L), "Legacy sampling bounds conflict")
  }
})

test_that("weak logistic information does not reject the strict hard pilot", {
  n <- 14L
  p <- 24L
  set.seed(371L)
  U <- matrix(stats::rnorm(n * p, sd = 0.3), n, p)
  # Generate the additional IV columns before the response to retain the
  # original weak-information regression fixture.
  stats::rnorm(n * 7L, sd = 0.3)
  y <- as.numeric(U[, 1L] - 0.3 * U[, 2L] + stats::rnorm(n, sd = 0.25) > 0)
  context <- hmamis_test_reference()$.hmamis_reference_proposal_context(
    U, U, y, 0.12, "logistic", list(s0 = 7L, slab = 1, bound = 4),
    c(5L, 8L), scheme = "hard"
  )
  prepared <- hmamis_test_reference()$.hmamis_reference_proposal_prepare(context, 1L)
  set.seed(251L)
  batch <- hmamis_test_reference()$.hmamis_reference_proposal_draw(context, prepared, 5L)
  expect_true(batch$valid)
  expect_identical(dim(batch$draws), c(p, 5L))
  expect_true(all(is.finite(batch$draws) & abs(batch$draws) < 4))
})

test_that("a user seed centres the structured pilot without setting activity", {
  n <- 14L
  p <- 24L
  set.seed(761L)
  U <- matrix(stats::rnorm(n * p, sd = 0.3), n, p)
  y <- U[, 3L] - 0.2 * U[, 5L] + stats::rnorm(n, sd = 0.3)
  theta0 <- rep(0.1, p)
  theta0[p] <- -3.8
  effective <- replace(theta0, p, -3.5)
  for (scheme in c("soft", "hard")) {
    prepare <- function(seed) {
      ctx <- hmamis_test_reference()$.hmamis_reference_proposal_context(
        U, U, y, 0.2, "linear", list(s0 = 4L, slab = 1, bound = 4),
        c(8L, 9L), scheme = scheme, theta0 = seed
      )
      hmamis_test_reference()$.hmamis_reference_proposal_prepare(ctx, 1L)$exported
    }
    original <- prepare(NULL)
    expect_identical(prepare(numeric(p)), original)
    proposal <- prepare(theta0)
    expect_identical(unlist(proposal$activity_r), numeric(p))
    dictionary <- proposal$dictionary_metadata
    expect_identical(dictionary$complete9, original$dictionary_metadata$complete9)
    expect_equal(unlist(dictionary$source_location9),
                 4 * atanh(effective[unlist(dictionary$complete9)] / 4))
    parent <- proposal$parent_proposal
    if (scheme == "soft") {
      expect_identical(lapply(parent$components, `[[`, "active"),
                       lapply(original$parent_proposal$components, `[[`, "active"))
      expect_true(all(vapply(parent$components, function(part) {
        identical(unlist(part$center_theta), effective)
      }, logical(1))))
      expect_gt(parent$components[[2L]]$coordinate_a[[p]], 0.001)
    } else {
      expect_identical(unlist(parent$components[[1L]]$active), p)
      expect_equal(unlist(parent$components[[1L]]$location), 4 * atanh(-3.5 / 4))
    }
  }
})

test_that("common native fits use nonzero starts without external runtime or tables", {
  skip_if(!HDEL:::hmamis_rhs_native_available(), "native RHS arithmetic is unavailable")
  n <- 10L
  p <- 16L
  set.seed(30103L)
  U <- matrix(stats::rnorm(n * p, sd = 0.35), n, p)
  y <- 0.8 * U[, 2L] + stats::rnorm(n, sd = 0.15)
  moment <- Moment(model = "linear", x = list(U = U, y = y))
  theta0 <- replace(rep(0.03, p), p, -0.4)
  caller_seed <- .Random.seed
  counts <- c(4L, 5L)
  threshold <- .01
  for (scheme in c("soft", "hard")) {
    problem <- ELproblem(
      moment, parameter_dim = p, theta0 = if (scheme == "hard") theta0,
      method = "HMAMIS", tuning = 0.2,
      prior = Prior(family = "rhs", dim = p, s0 = 2L),
      control = SolverControl(hmamis = list(scheme = scheme, batch_sizes = counts,
                                           support_threshold = threshold))
    )
    fit <- psolve(problem, theta0 = if (scheme == "soft") theta0, seed = 30119L)
    report <- diagnostics(fit)
    expect_identical(.Random.seed, caller_seed)
    expect_identical(report$engine, "moment_based")
    expect_identical(report$scheme, scheme)
    expect_identical(report$proposal_scope, "six_of_nine_coverage")
    expect_identical(report$parameter_bound, 100)
    expect_false(nzchar(system.file("hmamis-coverage", "numerics", package = "HDEL")))
    expect_identical(fit_status(fit), "completed")
    expect_identical(unname(report$start$actual), theta0)
    expect_identical(unname(report$start$proposal_center), theta0)
    expect_false(report$start$center_projected)
    expect_true(all(vapply(report$stage_receipts,
                           function(stage) all(stage$profile$certified), logical(1))))
    expect_true(report$final_receipt$finite_support_certified)
    expect_true(report$final_receipt$log_scale)
    expect_identical(report$final_receipt$counts, counts)
    if (scheme == "soft") {
      coverage <- report$final_receipt$coverage
      expect_identical(coverage$requested, "parent9")
      expect_equal(coverage$parent9_descriptors, 2)
      expect_gt(coverage$parent9_points, 0)
      expect_gt(report$stage_receipts[[1L]]$learning$coverage$parent9_points, 0)
    } else {
      expect_null(report$final_receipt$coverage)
    }
    draws <- parameter_draws(fit)
    expect_s4_class(fit, "ELresultHMAMIS")
    expect_identical(dim(draws), c(p, sum(counts)))
    expect_identical(fit@batch, rep(seq_along(counts), counts))
    for (type in c("ordinary", "eq4")) {
      weights <- importance_weights(fit, type = type)
      expect_true(length(weights) == ncol(draws) && all(is.finite(weights)))
      expect_equal(sum(weights), 1, tolerance = 1e-10)
    }
    ordinary <- drop(draws %*% importance_weights(fit, type = "ordinary"))
    support <- unname(which(abs(ordinary) > threshold))
    expect_equal(coef(fit, type = "ordinary"), ordinary)
    expect_identical(unname(selected_parameters(fit)), support)
    sparse <- drop(draws %*% importance_weights(fit, type = "eq4"))
    sparse[setdiff(seq_len(p), support)] <- 0
    expect_equal(coef(fit), sparse)
    expect_false(any(grepl("(^|_)ess($|_)", names(report), ignore.case = TRUE)))
    display <- paste(capture.output(show(fit)), collapse = "\n")
    expect_match(display, "Numerical checks  : passed", fixed = TRUE)
    expect_match(display, "Selected parameters:", fixed = TRUE)
    expect_false(grepl("lambda|ESS", display))
    history <- proposal_history(fit)
    expect_length(history, length(counts))
    if (scheme == "hard") {
      first <- history[[1L]]$parent_proposal$components[[1L]]
      expect_identical(unlist(first$active), p)
      last <- history[[length(counts)]]$parent_proposal$components[[1L]]
      expect_length(last$active, 1L)
    }
  }
})
