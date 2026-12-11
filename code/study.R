# Study execution infrastructure. Statistical code lives in the other R modules.

study_absolute_path <- function(path, root, must_work = FALSE) {
  if (length(path) != 1L || is.na(path) || !nzchar(path)) stop("Expected one nonempty path.")
  absolute <- grepl("^([A-Za-z]:[/\\\\]|[/\\\\]{1,2})", path)
  normalizePath(if (absolute) path else file.path(root, path), winslash = "/",
                mustWork = must_work)
}

study_load_config <- function(root, config = NULL, overrides = list()) {
  defaults <- list(run_id = "unified-r500", profile = "production", replicates = 500L,
                   seed = 731113L, workers = 1L, scenario_ids = NULL,
                   centroids_file = "centroids.csv", output_dir = "../simulation-results", resume = TRUE)
  allowed <- names(defaults)
  read_config <- function(path) {
    env <- new.env(parent = baseenv())
    sys.source(study_absolute_path(path, root, TRUE), envir = env)
    if (!exists("study_config", env, inherits = FALSE) || !is.list(env$study_config))
      stop("The configuration file must define a list named study_config.")
    if (is.null(names(env$study_config)) || any(!nzchar(names(env$study_config))) || anyDuplicated(names(env$study_config)))
      stop("Every study_config field must have one unique name.")
    if (length(setdiff(names(env$study_config), allowed)))
      stop("Unknown configuration fields: ", paste(setdiff(names(env$study_config), allowed), collapse = ", "))
    env$study_config
  }
  default_path <- file.path(root, "config.R")
  if (file.exists(default_path)) defaults <- modifyList(defaults, read_config(default_path), keep.null = TRUE)
  if (is.character(config) && length(config) == 1L) config <- read_config(config)
  if (!is.null(config) && !is.list(config)) stop("config must be NULL, a list, or a configuration-file path.")
  if (!is.list(overrides)) stop("overrides must be a named list.")
  for (value in list(config, overrides)) {
    if (length(value) && (is.null(names(value)) || any(!nzchar(names(value))) || anyDuplicated(names(value))))
      stop("Configuration and override fields must have unique names.")
  }
  supplied <- c(names(config), names(overrides))
  if (length(setdiff(supplied, allowed))) stop("Unknown configuration fields: ", paste(setdiff(supplied, allowed), collapse = ", "))
  config <- modifyList(modifyList(defaults, config %||% list(), keep.null = TRUE), overrides, keep.null = TRUE)
  for (field in c("replicates", "seed", "workers")) {
    value <- config[[field]]
    if (length(value) != 1L || !is.numeric(value) || !is.finite(value) ||
        value < 1 || value > .Machine$integer.max || value != floor(value))
      stop(field, " must be one positive integer.")
    config[[field]] <- as.integer(value)
  }
  if (length(config$run_id) != 1L || !grepl("^[A-Za-z0-9][A-Za-z0-9_-]*$", config$run_id))
    stop("run_id may contain letters, numbers, underscores and hyphens; start with a letter or number.")
  if (length(config$resume) != 1L || !is.logical(config$resume) || is.na(config$resume))
    stop("resume must be TRUE or FALSE.")
  if (!is.null(config$scenario_ids) && (!is.character(config$scenario_ids) ||
      !length(config$scenario_ids) || anyDuplicated(config$scenario_ids)))
    stop("scenario_ids must be NULL (all scenarios) or unique scenario names.")
  config
}

`%||%` <- function(x, y) if (is.null(x)) y else x

study_library_paths <- function(root) {
  series <- paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = ".")
  extra <- Sys.getenv("SIM_R_LIBRARY", unset = "")
  if (nzchar(extra)) extra <- strsplit(extra, .Platform$path.sep, fixed = TRUE)[[1L]] else extra <- character()
  candidates <- c(extra, file.path(root, "..", "simulation-runtime", "library", series), .libPaths())
  unique(normalizePath(candidates[dir.exists(candidates)], winslash = "/", mustWork = TRUE))
}

study_source_files <- function(root) {
  modules <- c("settings.R", "data.R", "curves.R", "gps.R", "bart.R", "analysis.R", "performance.R", "study.R", "checks.R")
  paths <- file.path(root, modules)
  paths[file.exists(paths)]
}

study_preflight <- function(root, config, strict = TRUE) {
  .libPaths(study_library_paths(root))
  versions <- c(R = as.character(getRversion()), required_packages())
  settings <- simulation_settings(config$profile)
  settings$replicates <- config$replicates
  settings$seed <- config$seed
  if (exists("validate_scenarios", mode = "function")) validate_scenarios(scenarios)
  selected <- scenarios
  if (!is.null(config$scenario_ids)) {
    unknown <- setdiff(config$scenario_ids, scenarios$name)
    if (length(unknown)) stop("Unknown scenarios: ", paste(unknown, collapse = ", "))
    # Keep registry order even when the command-line list has a different order.
    selected <- scenarios[scenarios$name %in% config$scenario_ids, , drop = FALSE]
  }
  if (!nrow(selected) || anyDuplicated(selected$name) || any(!grepl("^[A-Za-z0-9_-]+$", selected$name)))
    stop("The selected scenario registry is empty or has invalid IDs.")
  spatial <- list()
  spatial_input <- NULL
  readiness <- character()
  if (any(selected$spatial)) {
    path <- study_absolute_path(config$centroids_file, root)
    if (!file.exists(path)) {
      readiness <- paste0("Spatial scenarios require the actual study centroid CSV at ", path,
                          " (longitude, latitude; exactly ", paste(unique(selected$n[selected$spatial]), collapse = "/"),
                          " rows). Set centroids_file in config.R. No synthetic geometry is substituted.")
    } else {
      centroids <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
      for (n in unique(selected$n[selected$spatial])) spatial[[as.character(n)]] <- prepare_spatial(centroids, n)
      spatial_input <- list(file = basename(path), md5 = unname(tools::md5sum(path)), rows = nrow(centroids),
                            columns = names(centroids), row_order = "CSV order defines simulation area IDs")
    }
  }
  if (strict && length(readiness)) stop(readiness)
  list(config = config, settings = settings, scenarios = selected, versions = versions,
       spatial = spatial, spatial_input = spatial_input, ready = !length(readiness),
       readiness = readiness, library_paths = .libPaths())
}

study_hash_object <- function(object) {
  path <- tempfile("study-signature-", fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path, version = 2, compress = FALSE)
  unname(tools::md5sum(path))
}

study_manifest <- function(root, checked) {
  paths <- c(file.path(root, "run.R"), study_source_files(root), file.path(root, "config.R"))
  paths <- paths[file.exists(paths)]
  relative <- substring(normalizePath(paths, winslash = "/", mustWork = TRUE), nchar(normalizePath(root, winslash = "/")) + 2L)
  hashes <- setNames(unname(tools::md5sum(paths)), relative)
  snapshot <- setNames(lapply(paths, readLines, warn = FALSE), relative)
  computational_config <- checked$config[c("run_id", "profile", "replicates", "seed")]
  computational_config$scenario_ids <- checked$scenarios$name
  # config.R's actual values are frozen above. Its text is retained for provenance;
  # changing only workers/output paths does not invalidate numerical checkpoints.
  numerical_hashes <- hashes[names(hashes) != "config.R"]
  signature_data <- list(format_version = 1L, config = computational_config,
                         settings = checked$settings, scenarios = checked$scenarios,
                         source_md5 = numerical_hashes, versions = checked$versions,
                         platform = R.version$platform, spatial_input = checked$spatial_input)
  list(format_version = 1L, signature = study_hash_object(signature_data),
       created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
       config = checked$config, computational_config = computational_config,
       settings = checked$settings, scenarios = checked$scenarios, versions = checked$versions,
       platform = R.version$platform, source_md5 = hashes, source_snapshot = snapshot,
       spatial_input = checked$spatial_input, signature_data = signature_data)
}

study_atomic_rds <- function(object, path, overwrite = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (!overwrite && file.exists(path)) stop("Refusing to overwrite checkpoint or manifest: ", path)
  temporary <- tempfile(paste0(".", basename(path), "-"), tmpdir = dirname(path))
  on.exit(if (file.exists(temporary)) unlink(temporary), add = TRUE)
  saveRDS(object, temporary, compress = "gzip", version = 2)
  if (overwrite && file.exists(path)) unlink(path)
  if (!file.rename(temporary, path)) stop("Could not promote completed file to ", path)
  invisible(path)
}

study_replicate_streams <- function(seed, n) {
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
    } else assign(".Random.seed", old_seed, envir = .GlobalEnv)
  }, add = TRUE)
  set.seed(seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  streams <- vector("list", n)
  stream <- get(".Random.seed", envir = .GlobalEnv)
  for (i in seq_len(n)) {
    streams[[i]] <- stream
    stream <- parallel::nextRNGStream(stream)
  }
  streams
}

study_jobs <- function(manifest, run_dir) {
  streams <- study_replicate_streams(manifest$config$seed, manifest$config$replicates)
  index <- expand.grid(scenario = manifest$scenarios$name, replicate = seq_len(manifest$config$replicates),
                       stringsAsFactors = FALSE)
  lapply(seq_len(nrow(index)), function(i) {
    scenario <- index$scenario[i]
    replicate <- index$replicate[i]
    list(scenario = scenario, replicate = replicate, stream = streams[[replicate]],
         task_id = paste0(scenario, "/", sprintf("r%05d", replicate)),
         checkpoint = file.path(run_dir, "checkpoints", scenario, sprintf("r%05d.rds", replicate)))
  })
}

study_read_checkpoint <- function(job, signature) {
  object <- tryCatch(readRDS(job$checkpoint), error = function(e)
    stop("Unreadable checkpoint ", job$checkpoint, ": ", conditionMessage(e),
         ". Preserve/remove this damaged file before resuming; it was not accepted."))
  required <- c("estimates", "rates", "generated_data", "potential_outcomes", "truth_rates")
  if (!is.list(object) || !identical(object$signature, signature) ||
      !identical(object$task_id, job$task_id) || !identical(object$stream, job$stream) ||
      !all(required %in% names(object$result)) || !nrow(object$result$estimates) ||
      any(object$result$estimates$scenario != job$scenario) ||
      any(object$result$estimates$replicate != job$replicate))
    stop("Checkpoint identity or structure does not match the frozen study: ", job$checkpoint)
  object
}

study_execute_job <- function(job, context) {
  start <- proc.time()[["elapsed"]]
  scenario <- context$scenarios[match(job$scenario, context$scenarios$name), , drop = FALSE]
  spatial <- if (isTRUE(scenario$spatial)) context$spatial[[as.character(scenario$n)]] else NULL
  tryCatch({
    result <- run_replicate(scenario, job$replicate, job$stream, context$settings, spatial)
    object <- list(signature = context$signature, task_id = job$task_id, stream = job$stream,
                   scenario = job$scenario, replicate = job$replicate,
                   finished_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
                   worker_pid = Sys.getpid(), elapsed_seconds = proc.time()[["elapsed"]] - start,
                   result = result)
    study_atomic_rds(object, job$checkpoint)
    data.frame(task_id = job$task_id, status = "completed", worker_pid = Sys.getpid(),
               elapsed_seconds = object$elapsed_seconds, error = "", stringsAsFactors = FALSE)
  }, error = function(e) {
    message(job$task_id, ": ", conditionMessage(e))
    data.frame(task_id = job$task_id, status = "failed", worker_pid = Sys.getpid(),
               elapsed_seconds = proc.time()[["elapsed"]] - start, error = conditionMessage(e), stringsAsFactors = FALSE)
  })
}

study_export_results <- function(manifest, jobs, run_dir) {
  completed <- jobs[vapply(jobs, function(job) file.exists(job$checkpoint), logical(1))]
  tables <- c("estimates", "rates", "gps", "mi", "mixing", "truth_rates", "generated_data", "potential_outcomes")
  destination <- file.path(run_dir, "summary")
  dir.create(destination, showWarnings = FALSE)
  temporary <- tempfile(".summary-", tmpdir = run_dir)
  dir.create(temporary)
  connections <- setNames(vector("list", length(tables)), tables)
  schemas <- setNames(vector("list", length(tables)), tables)
  filenames <- setNames(paste0(tables, ifelse(tables %in% c("generated_data", "potential_outcomes"), ".csv.gz", ".csv")), tables)
  on.exit({
    for (connection in connections) if (!is.null(connection)) try(close(connection), silent = TRUE)
    if (dir.exists(temporary)) unlink(temporary, recursive = TRUE)
  }, add = TRUE)
  estimates <- vector("list", length(completed))
  for (i in seq_along(completed)) {
    fit <- study_read_checkpoint(completed[[i]], manifest$signature)$result
    estimates[[i]] <- fit$estimates
    for (table in tables) {
      data <- fit[[table]]
      if (is.null(data) || !nrow(data)) next
      first <- is.null(connections[[table]])
      if (first) {
        path <- file.path(temporary, filenames[[table]])
        connections[[table]] <- if (grepl("\\.gz$", path)) gzfile(path, "wt") else file(path, "wt")
        schemas[[table]] <- names(data)
      } else if (!identical(names(data), schemas[[table]])) {
        stop("Inconsistent ", table, " columns in ", completed[[i]]$task_id, "; no new summary was published.")
      }
      write.table(data, connections[[table]], sep = ",", row.names = FALSE, col.names = first,
                  quote = TRUE, qmethod = "double", na = "NA")
    }
  }
  for (table in tables) if (!is.null(connections[[table]])) {
    close(connections[[table]])
    connections[[table]] <- NULL
  }
  completion <- manifest$scenarios
  completion$planned_replicates <- manifest$config$replicates
  completion$completed_replicates <- as.integer(table(factor(
    vapply(completed, function(job) job$scenario, character(1)), levels = manifest$scenarios$name)))
  completion$unrun_replicates <- completion$planned_replicates - completion$completed_replicates
  write.csv(completion, file.path(temporary, "scenario_completion.csv"), row.names = FALSE)
  estimates <- do.call(rbind, estimates)
  if (length(completed)) {
    groups <- split(estimates, interaction(estimates$scenario, estimates$method, estimates$contrast, drop = TRUE))
    performance <- do.call(rbind, lapply(groups, summarize_group, planned = manifest$config$replicates))
    performance$mean_estimate <- performance$truth + performance$bias
    performance <- performance[order(match(performance$scenario, manifest$scenarios$name), performance$method, performance$contrast), , drop = FALSE]
    rownames(performance) <- NULL
    if (exists("add_scenario_metadata", mode = "function")) performance <- add_scenario_metadata(performance, manifest$scenarios)
  } else {
    performance <- data.frame(scenario = character(), method = character(), contrast = character(),
                              truth = numeric(), planned_replicates = integer(), completed_replicates = integer(),
                              bias = numeric(), rmse = numeric(), mean_estimate = numeric())
  }
  write.csv(performance, file.path(temporary, "performance.csv"), row.names = FALSE)
  paired <- if (length(completed) && exists("summarize_paired", mode = "function"))
    summarize_paired(estimates, planned = manifest$config$replicates, scenario_catalog = manifest$scenarios) else NULL
  if (!is.null(paired)) write.csv(paired, file.path(temporary, "paired_comparisons.csv"), row.names = FALSE)
  report <- c(paste("Run ID:", manifest$config$run_id), paste("Frozen study signature:", manifest$signature),
              paste("Profile:", manifest$config$profile),
              if (manifest$config$profile == "pilot") "PILOT: software/I/O checks only; not scientific performance evidence.",
              paste("Completed", length(completed), "of", length(jobs), "planned scenario-replicates."),
              "", if (length(completed)) format_performance_report(performance, length(completed)) else
                "No completed checkpoints: no estimates or performance metrics are available. Inspect execution_log.csv and resume.")
  writeLines(report, file.path(temporary, "summary.txt"))
  write.csv(manifest$scenarios, file.path(temporary, "scenario_registry.csv"), row.names = FALSE)
  for (path in list.files(temporary, full.names = TRUE)) {
    target <- file.path(destination, basename(path))
    if (file.exists(target)) unlink(target)
    if (!file.rename(path, target)) stop("Could not publish summary file ", target)
  }
  status <- list(run_id = manifest$config$run_id, signature = manifest$signature,
                 completed = length(completed), planned = length(jobs), complete = length(completed) == length(jobs),
                 summarized_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
  study_atomic_rds(status, file.path(run_dir, "status.rds"), overwrite = TRUE)
  message("Saved ", length(completed), "/", length(jobs), " scenario-replicates to ", destination)
  invisible(list(run_dir = run_dir, status = status, performance = performance, paired = paired))
}

study_dispatch <- function(root, config, action) {
  checked <- study_preflight(root, config, strict = action != "check")
  if (action == "check") {
    checks <- if (exists("study_scientific_checks", mode = "function")) study_scientific_checks() else TRUE
    message("Static checks passed. Selected scenarios: ", nrow(checked$scenarios),
            "; replicates per scenario: ", config$replicates,
            "; total jobs: ", nrow(checked$scenarios) * config$replicates, ".")
    message("R/package versions: ", paste(names(checked$versions), checked$versions, collapse = "; "))
    if (checked$ready) message("Run preflight passed.") else message("RUN NOT READY: ", checked$readiness)
    return(invisible(list(ready = checked$ready, readiness = checked$readiness, checks = checks,
                          scenarios = checked$scenarios, settings = checked$settings, versions = checked$versions)))
  }
  output_root <- study_absolute_path(config$output_dir, root)
  run_dir <- file.path(output_root, config$run_id)
  expected_manifest <- study_manifest(root, checked)
  manifest_path <- file.path(run_dir, "manifest.rds")
  if (file.exists(manifest_path)) {
    if (!config$resume && action == "run") stop("Run ID already exists and resume=FALSE: ", run_dir)
    manifest <- readRDS(manifest_path)
    if (!identical(manifest$signature, expected_manifest$signature))
      stop("The configuration, code, package/runtime versions or spatial input differ from this run's frozen manifest. ",
           "Use a fresh run_id; existing checkpoints were not modified.")
  } else {
    if (action == "summarize") stop("No frozen manifest exists at ", manifest_path)
    if (dir.exists(run_dir) && length(list.files(run_dir, all.files = TRUE, no.. = TRUE)))
      stop("Run directory is nonempty but has no manifest: ", run_dir, ". Choose a fresh run_id.")
    dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
    manifest <- expected_manifest
  }
  lock <- file.path(run_dir, ".run-lock")
  if (!dir.create(lock, showWarnings = FALSE))
    stop("This run is locked: ", lock, ". If a previous R process crashed, first confirm it and its workers have stopped, then remove only this lock directory and resume.")
  cluster <- NULL
  on.exit({
    if (!is.null(cluster)) try(parallel::stopCluster(cluster), silent = TRUE)
    unlink(lock, recursive = TRUE)
  }, add = TRUE)
  saveRDS(list(pid = Sys.getpid(), host = Sys.info()[["nodename"]], started = Sys.time()), file.path(lock, "owner.rds"))
  if (!file.exists(manifest_path)) {
    study_atomic_rds(manifest, manifest_path)
    write.csv(manifest$scenarios, file.path(run_dir, "scenario_registry.csv"), row.names = FALSE)
    writeLines(c("study_config <-", capture.output(dput(manifest$config))), file.path(run_dir, "frozen_config.R"))
    for (name in names(manifest$source_snapshot)) {
      path <- file.path(run_dir, "source", name)
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      writeLines(manifest$source_snapshot[[name]], path)
    }
    if (!is.null(checked$spatial_input)) {
      input_path <- study_absolute_path(config$centroids_file, root, TRUE)
      dir.create(file.path(run_dir, "inputs"), showWarnings = FALSE)
      if (!file.copy(input_path, file.path(run_dir, "inputs", "centroids.csv"))) stop("Could not freeze centroid input.")
      study_atomic_rds(checked$spatial, file.path(run_dir, "inputs", "spatial_matrices.rds"))
    }
  }
  jobs <- study_jobs(manifest, run_dir)
  exists <- vapply(jobs, function(job) file.exists(job$checkpoint), logical(1))
  for (job in jobs[exists]) study_read_checkpoint(job, manifest$signature)
  if (action == "summarize") return(study_export_results(manifest, jobs, run_dir))
  pending <- jobs[!exists]
  message("Run ", config$run_id, ": ", sum(exists), "/", length(jobs), " completed; ", length(pending), " jobs remaining.")
  if (config$profile == "pilot") message("PILOT numerical settings are only for software checks.")
  if (length(pending)) {
    context <- list(settings = checked$settings, scenarios = checked$scenarios,
                    spatial = checked$spatial, signature = manifest$signature)
    workers <- min(config$workers, length(pending))
    limits <- c(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", OPENBLAS_NUM_THREADS = "1",
                MKL_NUM_THREADS = "1", MKL_DYNAMIC = "FALSE", BLIS_NUM_THREADS = "1", VECLIB_MAXIMUM_THREADS = "1")
    original_limits <- Sys.getenv(names(limits), unset = NA_character_)
    on.exit({
      Sys.unsetenv(names(original_limits)[is.na(original_limits)])
      if (any(!is.na(original_limits))) do.call(Sys.setenv, as.list(original_limits[!is.na(original_limits)]))
    }, add = TRUE)
    do.call(Sys.setenv, as.list(limits))
    if (workers > 1L) {
      cluster <- parallel::makePSOCKcluster(workers, rscript_args = "--vanilla", setup_timeout = 60,
                                            timeout = 86400, outfile = file.path(run_dir, "workers.log"))
      initialize_worker <- function(paths, libraries, context) {
        .libPaths(libraries)
        for (path in paths) sys.source(path, envir = .GlobalEnv)
        assign(".study_worker_context", context, envir = .GlobalEnv)
        c(R = as.character(getRversion()), required_packages())
      }
      fit_worker <- function(job) study_execute_job(job, .study_worker_context)
      # Global environments are references in R serialization. These callbacks
      # must not capture this dispatch frame and resend all jobs/spatial matrices.
      environment(initialize_worker) <- globalenv()
      environment(fit_worker) <- globalenv()
      versions <- parallel::clusterCall(cluster, initialize_worker,
                                        study_source_files(root), checked$library_paths, context)
      if (!all(vapply(versions, identical, logical(1), checked$versions))) stop("Worker R/package versions differ from the frozen manifest.")
    }
    log_path <- file.path(run_dir, "execution_log.csv")
    failed <- 0L
    batches <- split(seq_along(pending), ceiling(seq_along(pending) / max(1L, workers * 2L)))
    done <- sum(exists)
    for (indices in batches) {
      batch <- pending[indices]
      statuses <- if (workers == 1L) lapply(batch, study_execute_job, context = context) else
        parallel::clusterApplyLB(cluster, batch, fit_worker)
      status <- do.call(rbind, statuses)
      write.table(status, log_path, sep = ",", row.names = FALSE, col.names = !file.exists(log_path),
                  append = file.exists(log_path), quote = TRUE, qmethod = "double")
      done <- done + sum(status$status == "completed")
      failed <- failed + sum(status$status == "failed")
      message("Checkpoints completed: ", done, "/", length(jobs), "; task failures this invocation: ", failed, ".")
    }
    if (!is.null(cluster)) { parallel::stopCluster(cluster); cluster <- NULL }
    if (failed) message("Failed tasks have no accepted checkpoint and will be retried on resume. See execution_log.csv.")
  }
  result <- study_export_results(manifest, jobs, run_dir)
  if (!result$status$complete) warning("The study is incomplete; inspect task failures and resume the same frozen run.")
  invisible(result)
}

study_cli <- function(entry) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) || any(args %in% c("--help", "-h"))) {
    cat("Usage: Rscript run.R check|run|summarize [--config file] [--profile production|pilot|source_numerics]\n",
        "       [--run-id ID] [--replicates N] [--seed N] [--workers N]\n",
        "       [--scenarios id1,id2] [--centroids CSV] [--output-dir DIR] [--no-resume]\n",
        "Without --scenarios, every scenario in the unified registry runs together.\n",
        "RStudio: source('run.R'); run_study(action='check'); run_study()\n", sep = "")
    return(invisible(NULL))
  }
  action <- args[1L]
  if (!action %in% c("check", "run", "summarize")) stop("First argument must be check, run or summarize.")
  config <- NULL
  overrides <- list()
  mapping <- c("--profile" = "profile", "--run-id" = "run_id", "--replicates" = "replicates", "--seed" = "seed",
               "--workers" = "workers", "--scenarios" = "scenario_ids", "--centroids" = "centroids_file", "--output-dir" = "output_dir")
  i <- 2L
  while (i <= length(args)) {
    flag <- args[i]
    if (flag == "--no-resume") { overrides$resume <- FALSE; i <- i + 1L; next }
    if (!flag %in% c(names(mapping), "--config")) stop("Unknown command-line option: ", flag)
    if (i == length(args)) stop("Missing value after ", flag)
    value <- args[i + 1L]
    if (flag == "--config") config <- value else {
      name <- unname(mapping[flag])
      if (name %in% c("replicates", "seed", "workers")) value <- suppressWarnings(as.numeric(value))
      if (name == "scenario_ids") value <- strsplit(value, ",", fixed = TRUE)[[1L]]
      overrides[[name]] <- value
    }
    i <- i + 2L
  }
  result <- entry(config = config, action = action, overrides = overrides)
  if (action == "run" && !isTRUE(result$status$complete))
    stop("The study has unfinished tasks. Checkpoints and partial summaries are saved; inspect execution_log.csv and resume.")
  invisible(result)
}
