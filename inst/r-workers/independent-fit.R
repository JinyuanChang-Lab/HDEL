# Private entry point for a single owned, local HDEL worker.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, grepl("^[1-4]$", args[2L]))
directory <- args[1L]
config <- readRDS(file.path(directory, "config.rds"))
.libPaths(config$paths)
namespace <- loadNamespace("HDEL")
if (!identical(normalizePath(getNamespaceInfo(namespace, "path"), winslash = "/"),
               normalizePath(config$package, winslash = "/"))) {
  stop("Worker loaded a different HDEL installation.")
}
if (!identical(RNGkind(), config$rng_kind)) do.call(RNGkind, as.list(config$rng_kind))
task <- readRDS(file.path(directory, "task.rds"))
stopifnot(is.function(task))
get(".hdel_independent_worker", namespace, inherits = FALSE)(directory, as.integer(args[2L]), task)
