# Relative paths are resolved from this directory. Workers are R processes.
study_config <- list(
  run_id = "unified-r500",
  profile = "production",
  replicates = 500L,
  seed = 731113L,
  workers = 1L,
  scenario_ids = NULL,                  # NULL runs every registered scenario
  centroids_file = "centroids.csv",
  output_dir = "../simulation-results",
  resume = TRUE
)
