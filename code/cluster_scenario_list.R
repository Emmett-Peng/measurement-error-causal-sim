# Write the ordered scenario list used by the Slurm array.

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script <- if (length(file_arg)) sub("^--file=", "", file_arg[[1L]]) else
  "cluster_scenario_list.R"
project_dir <- normalizePath(dirname(script), winslash = "/", mustWork = TRUE)
sys.source(file.path(project_dir, "settings.R"), envir = .GlobalEnv)

destination <- Sys.getenv("SIM_SCENARIO_FILE", unset = "")
if (!nzchar(destination)) stop("SIM_SCENARIO_FILE is required.")

requested <- Sys.getenv("SIM_SCENARIOS", unset = "")
if (nzchar(requested)) {
  selected <- trimws(strsplit(requested, ",", fixed = TRUE)[[1L]])
  selected <- selected[nzchar(selected)]
  unknown <- setdiff(selected, scenarios$name)
  if (length(unknown)) stop("Unknown SIM_SCENARIOS: ", paste(unknown, collapse = ", "))
  if (anyDuplicated(selected)) stop("SIM_SCENARIOS contains duplicates.")
  selected <- scenarios$name[scenarios$name %in% selected]
} else {
  include_spatial <- tolower(Sys.getenv("SIM_INCLUDE_SPATIAL", unset = "false")) %in%
    c("1", "true", "yes")
  selected <- scenarios$name[include_spatial | !scenarios$spatial]
}

if (!length(selected)) stop("No scenarios were selected.")
dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
writeLines(selected, destination)
message("Selected ", length(selected), " scenarios (",
        sum(scenarios$spatial[match(selected, scenarios$name)]), " spatial): ", destination)
