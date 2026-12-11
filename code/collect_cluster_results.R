# Validate scenario runs and combine their compact summary tables.
# Large replicate-level exports remain in their scenario-specific run folders.

required_env <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) stop(name, " is required.")
  value
}

scenario_file <- required_env("SIM_SCENARIO_FILE")
output_root <- required_env("SIM_OUTPUT_DIR")
base_run_id <- required_env("SIM_RUN_ID")
replicates <- as.integer(required_env("SIM_REPLICATES"))
if (!is.finite(replicates) || replicates < 1L) stop("SIM_REPLICATES is invalid.")

scenario_ids <- readLines(scenario_file, warn = FALSE)
scenario_ids <- scenario_ids[nzchar(scenario_ids)]
if (!length(scenario_ids) || anyDuplicated(scenario_ids))
  stop("The scenario file is empty or contains duplicates: ", scenario_file)

combined_dir <- file.path(output_root, paste0(base_run_id, "__combined"))
dir.create(combined_dir, recursive = TRUE, showWarnings = FALSE)

status_rows <- vector("list", length(scenario_ids))
table_names <- c("performance.csv", "paired_comparisons.csv",
                 "scenario_completion.csv", "scenario_registry.csv")
pieces <- setNames(lapply(table_names, function(x) list()), table_names)

for (i in seq_along(scenario_ids)) {
  scenario <- scenario_ids[[i]]
  scenario_run_id <- paste0(base_run_id, "__", scenario)
  run_dir <- file.path(output_root, scenario_run_id)
  status_path <- file.path(run_dir, "status.rds")
  status <- if (file.exists(status_path))
    tryCatch(readRDS(status_path), error = function(e) NULL) else NULL
  complete <- is.list(status) && isTRUE(status$complete) &&
    identical(as.integer(status$completed), replicates) &&
    identical(as.integer(status$planned), replicates)
  status_rows[[i]] <- data.frame(
    scenario = scenario, run_id = scenario_run_id, complete = complete,
    completed = if (is.list(status)) as.integer(status$completed) else NA_integer_,
    planned = if (is.list(status)) as.integer(status$planned) else replicates,
    run_dir = normalizePath(run_dir, winslash = "/", mustWork = FALSE),
    stringsAsFactors = FALSE
  )
  summary_dir <- file.path(run_dir, "summary")
  for (table_name in table_names) {
    path <- file.path(summary_dir, table_name)
    if (file.exists(path)) {
      data <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
      data$cluster_run_id <- scenario_run_id
      pieces[[table_name]][[length(pieces[[table_name]]) + 1L]] <- data
    }
  }
}

status_table <- do.call(rbind, status_rows)
write.csv(status_table, file.path(combined_dir, "cluster_scenario_status.csv"), row.names = FALSE)
file.copy(scenario_file, file.path(combined_dir, "scenario_list.txt"), overwrite = TRUE)

bind_strict <- function(items, label) {
  if (!length(items)) return(NULL)
  reference <- names(items[[1L]])
  if (!all(vapply(items, function(x) identical(names(x), reference), logical(1))))
    stop("Inconsistent columns while combining ", label, ".")
  do.call(rbind, items)
}

for (table_name in table_names) {
  combined <- bind_strict(pieces[[table_name]], table_name)
  if (!is.null(combined))
    write.csv(combined, file.path(combined_dir, table_name), row.names = FALSE)
}

summary_lines <- c(
  paste("Cluster run ID:", base_run_id),
  paste("Expected scenarios:", nrow(status_table)),
  paste("Complete scenarios:", sum(status_table$complete)),
  paste("Replicates per scenario:", replicates),
  paste("Combined summary directory:", normalizePath(combined_dir, winslash = "/", mustWork = TRUE))
)
writeLines(summary_lines, file.path(combined_dir, "cluster_summary.txt"))
cat(summary_lines, sep = "\n")
cat("\n")

if (any(!status_table$complete)) {
  failed <- status_table$scenario[!status_table$complete]
  stop("Incomplete scenarios: ", paste(failed, collapse = ", "),
       ". Resume the same SIM_RUN_ID; completed checkpoints will be skipped.")
}
