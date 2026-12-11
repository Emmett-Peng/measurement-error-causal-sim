# One configuration for the entire unified study.
# Paths below are relative to this code folder unless absolute.
# Set workers to the number of R processes your machine can support.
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
