test_that("the installed integration example is included and parseable", {
  example_file <- system.file(
    "examples", "high-dimensional-workflows.R", package = "HDEL"
  )

  expect_true(nzchar(example_file))
  expect_true(file.exists(example_file))
  expect_silent(parse(file = example_file))
})

test_that("the standalone multiplier solver is not a public interface", {
  expect_false("solve_lam" %in% getNamespaceExports("HDEL"))
})
