# Only arithmetic over numeric columns and parameters is portable.
.hdel_portable_formula_list <- function(moment, compiled, captured) {
  if (!is(captured, "Moment") || !is.function(compiled) ||
      isdebugged(compiled) || inherits(compiled, "functionWithTrace") ||
      !identical(formals(compiled), formals(function(theta, data) NULL))) return(FALSE)
  data <- moment@data
  equations <- moment@g
  unmasked <- function(e, names) {
    repeat {
      if (identical(e, baseenv())) return(TRUE)
      if (identical(e, emptyenv()) || any(vapply(names, exists,
          logical(1), envir = e, inherits = FALSE))) return(FALSE)
      e <- parent.env(e)
    }
  }
  as_list_classes <- c("data.frame", "matrix", "array", "numeric", "integer", "default")
  # User-defined S3 methods can turn nrow() and as.list() into callbacks.
  if (!unmasked(globalenv(), c("dim.data.frame", paste0("as.list.", as_list_classes)))) {
    return(FALSE)
  }
  same_base_method <- function(generic, class) {
    name <- paste(generic, class, sep = ".")
    base <- get0(name, envir = baseenv(), inherits = FALSE)
    identical(utils::getS3method(generic, class, optional = TRUE,
                                 envir = asNamespace("HDEL")), base)
  }
  if (!same_base_method("dim", "data.frame") ||
      !all(vapply(as_list_classes, function(x) same_base_method("as.list", x),
                  logical(1)))) return(FALSE)
  if (!identical(class(data), "data.frame") || !identical(captured@data, data) ||
      !length(equations) || is.object(equations) || anyDuplicated(names(data)) ||
      any(!nzchar(names(data))) || nrow(data) < 1L ||
      !all(vapply(data, function(x) is.numeric(x) && !is.object(x) &&
                  is.null(dim(x)) && all(is.finite(x)), logical(1)))) return(FALSE)
  env <- environment(compiled)
  if (identical(env, emptyenv()) || !identical(parent.env(env), asNamespace("HDEL"))) return(FALSE)
  bound <- c("lhs_list", "rhs_list", "formula_envs", "theta_names")
  if (!all(vapply(bound, function(x) exists(x, env, inherits = FALSE) &&
                  !bindingIsActive(x, env), logical(1)))) return(FALSE)
  if (!all(vapply(equations, function(x) identical(class(x), "formula") &&
                  length(x) == 3L, logical(1)))) return(FALSE)
  lhs <- lapply(equations, function(x) x[[2L]])
  rhs <- lapply(equations, function(x) x[[3L]])
  environments <- lapply(equations, environment)
  if (!identical(lhs, get("lhs_list", env, inherits = FALSE)) ||
      !identical(rhs, get("rhs_list", env, inherits = FALSE)) ||
      !identical(environments, get("formula_envs", env, inherits = FALSE))) return(FALSE)
  operators <- c("+", "-", "*", "/", "^", "(")
  # Reject masked arithmetic without forcing caller bindings.
  safe_environment <- function(e) {
    if (identical(e, baseenv())) return(TRUE)
    identical(e, globalenv()) && unmasked(e, operators)
  }
  if (!all(vapply(environments, safe_environment, logical(1)))) return(FALSE)
  names_in_scope <- c(names(data), get("theta_names", env, inherits = FALSE))
  safe_expr <- function(x, depth = 0L) {
    if (is.symbol(x)) return(as.character(x) %in% names_in_scope)
    if (is.numeric(x) && !is.object(x)) return(length(x) == 1L && is.finite(x))
    if (!is.call(x) || depth >= 128L || length(x) < 2L || length(x) > 3L ||
        !is.symbol(x[[1L]]) || !as.character(x[[1L]]) %in% operators) return(FALSE)
    all(vapply(as.list(x)[-1L], safe_expr, logical(1), depth = depth + 1L))
  }
  all(vapply(c(lhs, rhs), safe_expr, logical(1)))
}

# Keep live callbacks and custom priors on the caller.
.hdel_parallel_eligible <- function(problem, formula_lists = FALSE) {
  if (!is(problem, "ELproblem")) return(FALSE)
  prior <- problem@prior
  if (!is.null(prior) && !(is(prior, "Prior") && identical(prior@family, "gaussian")))
    return(FALSE)
  moment <- problem@moment
  fun <- moment@moment_fun
  if (!is.function(fun) || isdebugged(fun) || inherits(fun, "functionWithTrace") ||
      !identical(formals(fun), formals(function(theta) NULL)))
    return(FALSE)
  if (is.function(moment@g) && (isdebugged(moment@g) || inherits(moment@g, "functionWithTrace")))
    return(FALSE)
  env <- environment(fun)
  factory_names <- c("...", ".Generic", ".Object", ".nextMethod", "data", "extra",
                     "g", "model", "self", "x", "X", "Z", "default_names", "mf", "y",
                     "formula_vars", "formula_fun")
  if (identical(env, emptyenv()) || !identical(parent.env(env), asNamespace("HDEL")) ||
      any(!ls(env, all.names = TRUE) %in% factory_names)) return(FALSE)
  plain <- function(value) is.numeric(value) && !is.object(value) && all(is.finite(value))
  read_local <- function(name) {
    if (exists(name, env, inherits = FALSE) && !bindingIsActive(name, env))
      get(name, env, inherits = FALSE)
  }
  if (identical(moment@g, .builtin_moment_values) &&
      identical(body(fun), quote(g(theta, self@x)))) {
    self <- read_local("self")
    d <- moment@x
    return(is(self, "Moment") && identical(self@x, d) &&
           identical(read_local("g"), .builtin_moment_values) &&
           inherits(d, "HDELHMAMISModelData") && plain(d$U) && plain(d$V) && plain(d$y))
  }
  if (inherits(moment@g, "formula") && (identical(body(fun),
      quote(.regression_formula_moments(theta, X, Z, y, default_names))) ||
      identical(body(fun), quote({
      res <- y - drop(X %*% theta)
      res * Z
  })))) {
    X <- read_local("X")
    Z <- read_local("Z")
    y <- read_local("y")
    return(is.matrix(X) && is.matrix(Z) && !is.null(y) && is.null(dim(y)) &&
           nrow(X) == length(y) && nrow(Z) == length(y) && plain(X) && plain(Z) && plain(y))
  }
  if (isTRUE(formula_lists) && is.list(moment@g) &&
      identical(body(fun), quote(formula_fun(theta, self@data)))) {
    return(isTRUE(tryCatch(
      .hdel_portable_formula_list(moment, read_local("formula_fun"), read_local("self")),
      error = function(e) FALSE
    )))
  }
  FALSE
}

.mamis_reference_blas <- function() {
  # Avoid nested worker pools when the BLAS cannot be verified.
  path <- unname(extSoftVersion()["BLAS"])
  if (length(path) != 1L || is.na(path)) path <- ""
  path <- chartr("\\", "/", path)
  if (.Platform$OS.type == "windows" &&
      (!nzchar(path) || identical(tolower(basename(path)), "rblas.dll"))) {
    return(TRUE)
  }
  home <- normalizePath(R.home(), winslash = "/", mustWork = FALSE)
  bundled <- startsWith(path, paste0(home, "/")) &&
    grepl("^libRblas[.](so|dylib)([.]|$)", basename(path))
  netlib <- grepl("/blas/libblas[.]so([.]|$)", path)
  bundled || netlib
}

.hdel_parallel_plan <- function(setting, count, small, small_reason,
                                backend_limit = 4L, available = Inf,
                                guard_nested = FALSE, report_limit = FALSE) {
  requested <- setting$workers
  automatic <- identical(requested, "auto")
  workers <- if (automatic) backend_limit else min(requested, backend_limit)
  if (identical(requested, 1L)) {
    reason <- "serial_requested"
  } else if (guard_nested && isTRUE(getOption("HDEL.independent_worker"))) {
    workers <- 1L
    reason <- "nested_workers_disabled"
  } else if (count < 2L || (automatic && small)) {
    workers <- 1L
    reason <- small_reason
  } else {
    allocation <- suppressWarnings(as.numeric(Sys.getenv(c(
      "SLURM_CPUS_PER_TASK", "PBS_NP"), unset = NA_character_)))
    allocation <- allocation[is.finite(allocation) & allocation >= 1]
    check <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", unset = "false"))
    limits <- c(package_check_limit = if (check %in% c("true", "yes", "1")) 2L else Inf,
                scheduler_limit = min(Inf, floor(allocation)),
                cpu_limit = available, job_limit = count, backend_limit = backend_limit)
    limited_by <- names(limits)[which.min(limits)]
    workers <- min(workers, limits)
    reason <- if (workers == 1L) "one_worker_available" else if (automatic) "auto" else "requested"
    if (report_limit && workers < (if (automatic) Inf else requested)) reason <- limited_by
  }
  list(requested_workers = requested, planned_workers = as.integer(workers), reason = reason)
}

.hdel_cpu_file <- function(path) {
  if (!file.exists(path)) return(character())
  tryCatch(suppressWarnings(readLines(path, warn = FALSE)), error = function(e) character())
}

.hdel_linux_cpu_limits <- function() {
  # The process's affinity and cgroup CPU bandwidth are separate limits.
  status <- .hdel_cpu_file("/proc/self/status")
  mask <- sub("^Cpus_allowed_list:[[:space:]]*", "", grep("^Cpus_allowed_list:", status, value = TRUE))
  affinity <- Inf
  if (length(mask) == 1L && grepl("^[0-9]+(-[0-9]+)?(,[0-9]+(-[0-9]+)?)*$", mask)) {
    ranges <- strsplit(strsplit(mask, ",", fixed = TRUE)[[1L]], "-", fixed = TRUE)
    affinity <- sum(vapply(ranges, function(z) {
      x <- as.double(z)
      x[length(x)] - x[1L] + 1
    }, numeric(1)))
  }

  # Respect affinity and scheduler limits even without a resolved cgroup.
  groups <- strsplit(.hdel_cpu_file("/proc/self/cgroup"), ":", fixed = TRUE)
  quota <- Inf
  for (entry in groups) {
    if (length(entry) != 3L) next
    if (entry[1L] == "0" && !nzchar(entry[2L])) {
      mounts <- "/sys/fs/cgroup"
      files <- "cpu.max"
    } else if ("cpu" %in% strsplit(entry[2L], ",", fixed = TRUE)[[1L]]) {
      mounts <- file.path("/sys/fs/cgroup", c("cpu", "cpu,cpuacct", "cpuacct,cpu"))
      files <- c("cpu.cfs_quota_us", "cpu.cfs_period_us")
    } else next
    path <- entry[3L]
    if (!startsWith(path, "/") || grepl("(^|/)[.][.]?(/|$)", path)) path <- "/"
    for (mount in mounts[dir.exists(mounts)]) {
      dirs <- mount
      relative <- sub("/+$", "", path)
      while (nzchar(relative) && relative != "/") {
        dirs <- c(dirs, paste0(mount, relative))
        relative <- dirname(relative)
      }
      for (dir in dirs) {
        cpu_file <- function(n) .hdel_cpu_file(file.path(dir, n))
        values <- if (length(files) == 1L) {
          unlist(strsplit(trimws(cpu_file(files)), "[[:space:]]+"), use.names = FALSE)
        } else unlist(lapply(files, cpu_file), use.names = FALSE)
        values <- suppressWarnings(as.double(values))
        if (length(values) == 2L && all(is.finite(values) & values > 0)) {
          quota <- min(quota, max(1, floor(values[1L] / values[2L])))
        }
      }
    }
  }
  c(affinity, quota)
}

.hdel_density_cpu_budget <- function(automatic) {
  cpus <- parallel::detectCores(logical = !automatic)
  if (length(cpus) != 1L || !is.finite(cpus) || cpus < 1L) {
    cpus <- parallel::detectCores(logical = TRUE)
  }
  if (length(cpus) != 1L || !is.finite(cpus) || cpus < 1L) cpus <- 1L
  omp <- suppressWarnings(as.numeric(Sys.getenv("OMP_THREAD_LIMIT", unset = NA_character_)))
  limits <- c(cpus, omp)
  if (identical(Sys.info()[["sysname"]], "Linux")) limits <- c(limits, .hdel_linux_cpu_limits())
  min(floor(limits[is.finite(limits) & limits >= 1]))
}

.hdel_density_parallel_plan <- function(setting, count, small, small_reason) {
  .hdel_parallel_plan(setting, count, small, small_reason,
                      backend_limit = .Machine$integer.max,
                      available = .hdel_density_cpu_budget(identical(setting$workers, "auto")),
                      guard_nested = TRUE, report_limit = TRUE)
}

.pg_linear_gradient_plan <- function(control, problem, multiplier_penalty,
                                     options, verbose, prepared) {
  setting <- .parallel_control(control)
  requested <- setting$workers
  serial <- function(reason) list(
    requested_workers = requested, planned_workers = 1L, reason = reason
  )
  if (identical(requested, 1L)) return(serial("serial_requested"))
  if (prepared || isTRUE(getOption("HDEL.independent_worker"))) {
    return(serial("outer_collection"))
  }
  if (isTRUE(verbose)) return(serial("verbose_serial"))
  if (!identical(multiplier_penalty, "L1")) {
    return(serial("unsupported_multiplier_penalty"))
  }
  moment <- problem@moment
  model <- moment@x
  if (!identical(moment@g, .builtin_moment_values) ||
      !inherits(model, "HDELHMAMISModelData") ||
      !isTRUE(model$model %in% c("linear", "linearIV"))) {
    return(serial("unsupported_moment"))
  }
  if (!is.function(moment@moment_fun) || isdebugged(moment@moment_fun) ||
      isdebugged(moment@g) || inherits(moment@moment_fun, "functionWithTrace") ||
      inherits(moment@g, "functionWithTrace")) {
    return(serial("instrumented_moment"))
  }
  if (!identical(getOption("matprod", "default"), "default")) {
    return(serial("unsupported_matrix_product"))
  }
  n <- as.double(nrow(model$U))
  p <- as.double(ncol(model$U))
  r <- as.double(ncol(model$V))
  if (length(n) != 1L || length(p) != 1L || length(r) != 1L) {
    return(serial("unsupported_moment"))
  }
  # Estimate work from two moment evaluations per coordinate.
  work <- n * p * (p + r)
  limit <- options$max_iter
  if (!is.numeric(limit) || length(limit) != 1L || !is.finite(limit) ||
      limit < 24 || n < 40 || p < 240 || work < 2^23 ||
      (identical(requested, "auto") && work < 2^24)) {
    return(serial("small_gradient_workload"))
  }
  if (work > 2^29) return(serial("gradient_workspace_limit"))
  if (!.hdel_parallel_eligible(problem)) return(serial("unsupported_moment"))
  if (!.mamis_reference_blas()) return(serial("blas_thread_safety_unverified"))
  hardware <- parallel::detectCores(logical = FALSE)
  if (length(hardware) != 1L || !is.finite(hardware) || hardware < 2L) {
    return(serial("one_worker_available"))
  }
  .hdel_parallel_plan(setting, min(as.integer(hardware), as.integer(p)), FALSE,
                        "small_gradient_workload")
}

.mamis_single_batch_plan <- function(control, problem, prior, nu, options,
                                    verbose, prepared) {
  setting <- .parallel_control(control)
  requested <- setting$workers
  plan <- function(reason) list(requested_workers = requested, planned_workers = 1L,
                                reason = reason)
  if (identical(requested, 1L)) return(plan("serial_requested"))
  if (prepared || isTRUE(getOption("HDEL.independent_worker"))) {
    return(plan("outer_collection"))
  }
  if (isTRUE(verbose)) return(plan("verbose_serial"))
  if (!is.finite(nu) || nu <= 0) return(plan("unpenalized_profile"))
  if ((!is.null(prior) && !(is(prior, "Prior") && identical(prior@family, "gaussian"))) ||
      !.hdel_parallel_eligible(problem)) return(plan("callback_not_portable"))

  moment <- problem@moment
  if (inherits(moment@x, "HDELHMAMISModelData")) {
    n <- nrow(moment@x$V)
    r <- ncol(moment@x$V)
  } else {
    Z <- get("Z", envir = environment(moment@moment_fun), inherits = FALSE)
    n <- nrow(Z)
    r <- ncol(Z)
  }
  fields <- options[c("K_iter", "nk0", "nk_step")]
  if (!all(vapply(fields, function(x) is.numeric(x) && length(x) == 1L &&
                  is.finite(x) && x >= 0 && x == floor(x),
                  logical(1)))) return(plan("invalid_batch_workload"))
  k <- as.double(fields$K_iter)
  last <- as.double(fields$nk0) + (k - 1) * as.double(fields$nk_step)
  total <- k * (as.double(fields$nk0) + last) / 2
  if (last < 2 || total < 2 ||
      (identical(requested, "auto") && (last < 32 || total * n * r < 2^18))) {
    return(plan("small_multiplier_workload"))
  }
  if (!.mamis_reference_blas()) return(plan("blas_thread_safety_unverified"))
  hardware <- parallel::detectCores(logical = FALSE)
  if (!is.finite(hardware) || hardware < 2L) {
    return(plan("one_worker_available"))
  }
  .hdel_parallel_plan(setting, min(as.integer(hardware), last), FALSE,
                        "small_multiplier_workload")
}

.hdel_preserve_worker_rng <- function(expression) {
  existed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (existed) seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  on.exit({
    if (!identical(RNGkind(), kind)) do.call(RNGkind, as.list(kind))
    if (existed) {
      assign(".Random.seed", seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  force(expression)
}

.hdel_atomic_rds <- function(object, destination) {
  part <- paste0(destination, ".part")
  on.exit(unlink(part), add = TRUE)
  saveRDS(object, part, compress = FALSE)
  if (!file.rename(part, destination)) stop("Cannot publish the worker payload.", call. = FALSE)
}

.hdel_worker_path <- function(directory, key, slot) {
  file.path(directory, paste0(key, "-", slot, ".rds"))
}

.hdel_independent_worker <- function(directory, slot, task) {
  options(HDEL.independent_worker = TRUE, warn = 0L)
  last <- 0L
  .hdel_atomic_rds(TRUE, .hdel_worker_path(directory, "ready", slot))
  request <- .hdel_worker_path(directory, "request", slot)
  result <- .hdel_worker_path(directory, "result", slot)
  while (!file.exists(file.path(directory, "stop"))) {
    # Do not reread a finished request while the parent replaces it.
    if (file.exists(result)) {
      Sys.sleep(0.015)
      next
    }
    input <- if (file.exists(request)) {
      tryCatch(readRDS(request), error = function(e) {
        if (file.exists(request)) stop(e)  # Atomic writes make corruption an error.
        NULL                               # The parent just removed a finished request.
      })
    } else NULL
    if (is.null(input) || identical(input$id, last)) {
      Sys.sleep(0.015)
      next
    }
    last <- input$id
    events <- list()
    capture <- function(cnd, restart) {
      events[[length(events) + 1L]] <<- cnd
      tryInvokeRestart(restart)
    }
    answer <- withCallingHandlers(
      tryCatch(list(value = task(input$index), error = NULL),
               error = function(cnd) list(value = NULL, error = cnd)),
      warning = function(cnd) capture(cnd, "muffleWarning"),
      message = function(cnd) capture(cnd, "muffleMessage")
    )
    .hdel_atomic_rds(c(list(id = last, events = events), answer), result)
  }
  invisible(NULL)
}

.hdel_remove_worker_directory <- function(directory) {
  path <- normalizePath(directory, winslash = "/", mustWork = FALSE)
  root <- normalizePath(tempdir(), winslash = "/", mustWork = FALSE)
  if (identical(dirname(path), root) && startsWith(basename(path), "hdel-indep-")) {
    for (i in seq_len(5L)) {
      unlink(path, recursive = TRUE)
      if (!dir.exists(path)) break
      Sys.sleep(0.03)
    }
  }
}

.hdel_pool_round <- function(indices, pending, task, state, workers,
                             pilot_seconds, auto, startup_allowance = 0.55) {
  if (isTRUE(auto)) {
    estimated_serial <- (1 + length(pending)) * pilot_seconds
    optimistic <- (1 + ceiling(length(pending) / workers)) * pilot_seconds +
      max(0.75, startup_allowance)
    if (estimated_serial - optimistic < max(0.25, 0.2 * estimated_serial))
      return("startup_cost_exceeds_savings")
  }
  directory <- tempfile("hdel-indep-")
  if (!dir.create(directory)) return("workspace_unavailable")
  handles <- list()
  on.exit({
    if (length(handles)) {
      file.create(file.path(directory, "stop"))
      for (process in handles) {
        if (process$is_alive()) process$wait(100L)
        if (process$is_alive()) process$kill()
        process$wait(1000L)
      }
    }
    .hdel_remove_worker_directory(directory)
  }, add = TRUE)
  script <- system.file("r-workers", "independent-fit.R", package = "HDEL")
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  if (!nzchar(script) || !file.exists(rscript)) return("worker_runtime_unavailable")

  begun <- unname(proc.time()[["elapsed"]])
  task_file <- file.path(directory, "task.rds")
  saveRDS(task, task_file, compress = FALSE)
  bytes <- file.info(task_file)$size
  # Include data transfer and reuse the completed pilot task.
  if (!is.finite(bytes) || bytes > 128 * 1024^2) return("worker_input_too_large")
  if (isTRUE(auto)) {
    serial <- (1 + length(pending)) * pilot_seconds
    choices <- seq.int(2L, workers)
    cost <- pilot_seconds + ceiling(length(pending) / choices) * pilot_seconds +
      startup_allowance + 0.12 * choices +
      (bytes * choices + length(pending) * state$result_bytes) / (32 * 1024^2)
    best <- which.min(cost)
    if (!length(best) || serial - cost[best] < max(0.25, 0.2 * serial))
      return("startup_cost_exceeds_savings")
    workers <- choices[best]
  }
  state$planned <- workers
  library <- getNamespaceInfo(asNamespace("HDEL"), "path")
  saveRDS(list(paths = unique(c(dirname(library), .libPaths())), package = library,
               rng_kind = RNGkind()), file.path(directory, "config.rds"), compress = FALSE)
  limits <- stats::setNames(rep("1", 7L), c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT",
    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS"))
  for (slot in seq_len(workers)) {
    handles[[slot]] <- processx::process$new(rscript, c("--vanilla", script, directory, slot),
      env = c("current", limits), stdout = .hdel_worker_path(directory, "stdout", slot),
      stderr = .hdel_worker_path(directory, "stderr", slot), cleanup = TRUE,
      cleanup_tree = FALSE, supervise = TRUE, windows_hide_window = TRUE)
  }
  ready <- vapply(seq_len(workers), function(slot) .hdel_worker_path(directory, "ready", slot), "")
  while (!all(file.exists(ready))) {
    if (!all(vapply(handles, function(p) p$is_alive(), logical(1)))) return("worker_start_failed")
    if (proc.time()[["elapsed"]] - begun > 20) return("worker_start_timeout")
    Sys.sleep(0.02)
  }
  state$setup_seconds <- unname(proc.time()[["elapsed"]] - begun)
  start <- unname(proc.time()[["elapsed"]])
  busy <- integer(workers)
  next_task <- 1L
  dispatch <- function(slot) {
    if (next_task > length(pending)) {
      busy[slot] <<- 0L
    } else {
      id <- pending[next_task]
      .hdel_atomic_rds(list(id = id, index = indices[[id]]), .hdel_worker_path(directory, "request", slot))
      busy[slot] <<- id
      next_task <<- next_task + 1L
    }
  }
  for (slot in seq_len(workers)) dispatch(slot)
  while (any(busy > 0L)) {
    progressed <- FALSE
    for (slot in which(busy > 0L)) {
      file <- .hdel_worker_path(directory, "result", slot)
      if (file.exists(file)) {
        response <- readRDS(file)
        if (!is.list(response) || !identical(response$id, busy[slot]) ||
            !all(c("events", "value", "error") %in% names(response))) return("worker_payload_mismatch")
        state$records[busy[slot]] <- list(response)
        state$slots <- unique(c(state$slots, slot))
        unlink(c(.hdel_worker_path(directory, "request", slot), file))
        dispatch(slot)
        progressed <- TRUE
      } else if (!handles[[slot]]$is_alive()) {
        return("worker_exited")
      }
    }
    if (!progressed) Sys.sleep(0.015)
  }
  state$worker_seconds <- unname(proc.time()[["elapsed"]] - start)
  "parallel_completed"
}

.hdel_fit_worker_math_reason <- function(problem, runtime = hdel_reduction_runtime_cpp()) {
  # Keep fits on the caller if single-thread workers would regroup reductions.
  if (!identical(getOption("matprod", "default"), "default"))
    return("worker_matrix_product_unverified")
  if (!.mamis_reference_blas()) return("worker_blas_unverified")
  if (runtime[["groups"]] <= 1L) return(NULL)
  moment <- problem@moment
  if (inherits(moment@x, "HDELHMAMISModelData")) {
    n <- nrow(moment@x$V)
    r <- ncol(moment@x$V)
  } else if (is.list(moment@g)) {
    n <- nrow(moment@data)
    r <- length(moment@g)
  } else {
    Z <- get("Z", envir = environment(moment@moment_fun), inherits = FALSE)
    n <- nrow(Z)
    r <- ncol(Z)
  }
  p <- length(problem@theta0)
  if (identical(problem@method, "MISSPEC")) p <- p + r
  if (max(n, 2 * r, 2 * p) >= runtime[["threshold"]])
    return("worker_reduction_order")
  NULL
}

.hdel_parallel_map <- function(indices, task, control, problem, eligible = TRUE) {
  .hdel_independent_map(indices, task, .parallel_control(control), eligible,
    portable = function() .hdel_parallel_eligible(problem, formula_lists = TRUE),
    math_check = function() .hdel_fit_worker_math_reason(problem)
  )
}

# Internal numeric tasks only; never bypass callback checks for user code.
.hdel_parallel_numeric_map <- function(indices, task, parallel, eligible) {
  # Use a higher startup threshold for small diagnostic jobs.
  .hdel_independent_map(indices, task, .validate_parallel_control(parallel), eligible,
                        portable = function() TRUE, small_reason = "small_diagnostic_workload",
                        startup_allowance = 2.0)
}

.hdel_independent_map <- function(indices, task, setting, eligible, portable,
                                  small_reason = "caller_execution_required",
                                  startup_allowance = 0.55, math_check = NULL) {
  requested <- setting$workers
  automatic <- identical(requested, "auto")
  count <- length(indices)
  began <- unname(proc.time()[["elapsed"]])
  receipt <- list(requested_workers = requested, planned_workers = 1L, used_workers = 1L,
                  backend = "serial", reason = "serial_requested", pilot_seconds = 0,
                  setup_seconds = 0, worker_seconds = 0, jobs = count)
  serial <- function(reason) {
    values <- lapply(indices, task)
    receipt$reason <- reason
    receipt$elapsed_seconds <- unname(proc.time()[["elapsed"]] - began)
    list(values = values, receipt = receipt)
  }
  if (identical(requested, 1L)) return(serial("serial_requested"))
  if (count < (if (automatic) 3L else 2L)) return(serial("too_few_independent_jobs"))
  if (!isTRUE(eligible)) return(serial(small_reason))
  if (!identical(as.integer(getOption("warn", 0L)), 0L))
    return(serial("caller_execution_required"))
  if (isTRUE(getOption("HDEL.independent_worker"))) return(serial("nested_workers_disabled"))
  if (!isTRUE(portable())) return(serial("callback_not_portable"))
  if (!is.null(math_check)) {
    reason <- math_check()
    if (!is.null(reason)) return(serial(reason))
  }
  if (!.hdel_preserve_worker_rng(requireNamespace("processx", quietly = TRUE)))
    return(serial("optional_worker_runtime_missing"))
  hardware <- parallel::detectCores(logical = TRUE)
  if (!is.finite(hardware) || hardware < 1L) hardware <- 1L
  limit <- .hdel_parallel_plan(list(workers = if (automatic) 4L else requested),
                               count, FALSE, "too_few_independent_jobs")$planned_workers
  workers <- as.integer(min(hardware, limit))
  if (workers < 2L) return(serial("one_worker_available"))

  values <- vector("list", count)
  pending <- seq_len(count)
  state <- new.env(parent = emptyenv())
  state$records <- vector("list", count)
  state$slots <- integer()
  state$planned <- 1L
  state$setup_seconds <- state$worker_seconds <- state$result_bytes <- 0
  if (automatic) {
    start <- unname(proc.time()[["elapsed"]])
    values[1L] <- list(task(indices[[1L]]))
    receipt$pilot_seconds <- unname(proc.time()[["elapsed"]] - start)
    pending <- pending[-1L]
    workers <- min(workers, length(pending))
    state$result_bytes <- as.double(utils::object.size(values[[1L]]))
  }
  why <- .hdel_preserve_worker_rng(tryCatch(
    .hdel_pool_round(indices, pending, task, state, workers, receipt$pilot_seconds,
                     automatic, startup_allowance),
    error = function(e) "worker_transport_failed"
  ))
  for (id in pending) {
    record <- state$records[[id]]
    if (is.null(record)) {
      values[id] <- list(task(indices[[id]]))
      next
    }
    for (cnd in record$events) {
      if (inherits(cnd, "warning")) warning(cnd) else message(cnd)
    }
    if (!is.null(record$error)) stop(record$error)
    values[id] <- list(record$value)
  }
  receipt$planned_workers <- as.integer(state$planned)
  receipt$used_workers <- as.integer(max(1L, length(state$slots)))
  receipt$backend <- if (receipt$used_workers > 1L) "processx" else "serial"
  receipt$reason <- why
  receipt$setup_seconds <- state$setup_seconds
  receipt$worker_seconds <- state$worker_seconds
  receipt$elapsed_seconds <- unname(proc.time()[["elapsed"]] - began)
  list(values = values, receipt = receipt)
}
