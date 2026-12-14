# Reference-only definitions used by the source regression tests.

.hmamis_coverage_profile_native <- function(model, draws, nu, stage,
                                       lambda = NULL, opt_list = list(),
                                       workers = 1L) {
  stage <- .validate_count(stage, "stage")
  workers <- .validate_count(workers, "workers")
  if (!inherits(model, "HDELHMAMISModelData") || !is.matrix(draws) ||
      !is.numeric(draws) || is.complex(draws) || nrow(draws) != model$p ||
      !ncol(draws) || any(!is.finite(draws)) || workers > 4L ||
      !is.numeric(nu) || is.complex(nu) || length(nu) != 1L ||
      !is.finite(nu) || nu <= 0) {
    stop("Invalid native HMAMIS profile inputs.", call. = FALSE)
  }
  tolerance <- .hmamis_profile_limit(stage)
  if (is.null(lambda)) {
    lambda <- .hmamis_coverage_cold_candidates(model, draws, nu, tolerance, opt_list)
  }
  proof <- hmamis_coverage_profile_proof_cpp(
    model$U, model$V, model$y, draws, lambda, nu, model$binary, tolerance, workers
  )
  proof$lambda <- lambda
  proof
}

.hmamis_coverage_cold_candidates <- function(model, draws, nu, tolerance, options) {
  do.call(cbind, lapply(seq_len(ncol(draws)), function(index) {
    G <- .builtin_moment_values(draws[, index], model)
    as.numeric(hmamis_profile_cpp(G, nu, tolerance, options)$lambda)
  }))
}

.hmamis_coverage_native_context <- function(model, nu, prior, options, execution) {
  list(model = model, nu = nu, options = options, execution = execution,
       rhs = .hmamis_coverage_prior_cache(prior, execution))
}

.hmamis_coverage_profile <- function(ctx, draws, stage, execution) {
  model <- ctx$model
  limit <- .hmamis_profile_limit(stage)
  workers <- execution$planned_workers
  started <- proc.time()[["elapsed"]]
  candidate <- hmamis_coverage_candidates_cpp(
    model$U, model$V, model$y, draws, ctx$nu, model$binary, limit, workers
  )
  candidate_seconds <- proc.time()[["elapsed"]] - started
  proof_start <- proc.time()[["elapsed"]]
  proof <- .hmamis_coverage_profile_native(model, draws, ctx$nu, stage, candidate$lambda,
                                      workers = workers)
  proof_seconds <- proc.time()[["elapsed"]] - proof_start
  rejected <- which(!proof$certified)
  repair_start <- proc.time()[["elapsed"]]
  if (length(rejected)) {
    x <- draws[, rejected, drop = FALSE]
    # Repair rejected points in draw order without changing the certificate.
    repaired <- .hmamis_coverage_cold_candidates(model, x, ctx$nu, limit / 16, ctx$options)
    verified <- .hmamis_coverage_profile_native(model, x, ctx$nu, stage, repaired,
                                           workers = workers)
    for (name in c("certified", "logK", "lower", "upper", "gap", "status", "plateau")) {
      proof[[name]][rejected] <- verified[[name]]
    }
  }
  failed <- which(!proof$certified)
  if (length(failed)) {
    stop(sprintf(paste0("Structured HMAMIS failed native profile certification in batch %d, ",
                        "draw %d (%s; %d rejected after repair)."),
                 stage, failed[1L], proof$status[failed[1L]], length(failed)), call. = FALSE)
  }
  proof$lambda <- NULL
  proof$receipt <- c(proof$receipt, list(
    candidate_workers = as.integer(candidate$workers),
    fallback_count = length(rejected),
    extended_polish = sum(candidate$extended_polish),
    candidate_seconds = candidate_seconds,
    proof_seconds = proof_seconds,
    fallback_seconds = proc.time()[["elapsed"]] - repair_start,
    output_order = "input_point_order",
    parallel = c(execution, list(used_workers = as.integer(proof$receipt$worker_count)))
  ))
  proof
}

