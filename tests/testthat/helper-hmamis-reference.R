# Load the historical proposal and profile references only from the test tree.
hmamis_test_reference <- function(root = testthat::test_path("fixtures", "hmamis-reference")) {
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  env <- new.env(parent = asNamespace("HDEL"))
  env$.hmamis_proposal_helpers <- function(files) {
    ns <- new.env(parent = baseenv())
    for (file in files) {
      path <- file.path(root, "proposal", file)
      if (!file.exists(path)) {
        path <- system.file("hmamis-coverage", "proposal", file,
                            package = "HDEL", mustWork = TRUE)
      }
      sys.source(path, envir = ns)
    }
    fragments <- c("reference-anchor.R", "reference-coverage.R",
                   "reference-prior-matched.R", "reference-soft.R")
    for (file in fragments) sys.source(file.path(root, "proposal", file), envir = ns)
    ns
  }
  for (file in c("proposal-reference.R", "profile-reference.R")) {
    sys.source(file.path(root, file), envir = env)
  }
  env
}
