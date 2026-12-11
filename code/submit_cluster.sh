#!/bin/bash

set -euo pipefail

PROJECT_DIR="${SIM_PROJECT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PROFILE="${SIM_PROFILE:-production}"
REPLICATES="${SIM_REPLICATES:-500}"
SEED="${SIM_SEED:-731113}"
CPUS_PER_TASK="${SIM_CPUS_PER_TASK:-4}"
MAX_CONCURRENT="${SIM_MAX_CONCURRENT:-8}"
WALLTIME="${SIM_WALLTIME:-24:00:00}"
MEM_PER_CPU="${SIM_MEM_PER_CPU:-3G}"
ACCOUNT="${SIM_ACCOUNT:?Set SIM_ACCOUNT to your Slurm allocation account}"
RUN_ID="${SIM_RUN_ID:-unified-$(date +%Y%m%d-%H%M%S)}"
OUTPUT_DIR="${SIM_OUTPUT_DIR:-$PROJECT_DIR/../simulation-results}"
CENTROIDS_FILE="${SIM_CENTROIDS_FILE:-$PROJECT_DIR/centroids.csv}"
R_MODULE="${R_MODULE:-r/4.5.0}"
INCLUDE_SPATIAL="${SIM_INCLUDE_SPATIAL:-false}"
SCENARIO_FILE="${SIM_SCENARIO_FILE:-$OUTPUT_DIR/${RUN_ID}__cluster/scenario_list.txt}"

for value in "$REPLICATES" "$SEED" "$CPUS_PER_TASK" "$MAX_CONCURRENT"; do
  if ! [[ "$value" =~ ^[1-9][0-9]*$ ]]; then
    echo "ERROR: replicate, seed, CPU and concurrency values must be positive integers." >&2
    exit 2
  fi
done
if ! [[ "$RUN_ID" =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]]; then
  echo "ERROR: SIM_RUN_ID may contain only letters, numbers, underscores and hyphens." >&2
  exit 2
fi

for file in run.R settings.R run_cluster_scenario.sbatch \
            collect_cluster_results.R collect_cluster_results.sbatch \
            cluster_scenario_list.R; do
  if [[ ! -r "$PROJECT_DIR/$file" ]]; then
    echo "ERROR: cannot read $PROJECT_DIR/$file" >&2
    exit 1
  fi
done

mkdir -p "$PROJECT_DIR/logs" "$OUTPUT_DIR" "$(dirname "$SCENARIO_FILE")"
cd "$PROJECT_DIR"
module load "$R_MODULE"

R_SERIES=$(Rscript --vanilla -e 'cat(paste(R.version$major, sub("\\..*$", "", R.version$minor), sep="."))')
export SIM_R_LIBRARY="${SIM_R_LIBRARY:-$PROJECT_DIR/library/$R_SERIES}"
export SIM_PROJECT_DIR="$PROJECT_DIR"
export SIM_PROFILE="$PROFILE"
export SIM_REPLICATES="$REPLICATES"
export SIM_SEED="$SEED"
export SIM_RUN_ID="$RUN_ID"
export SIM_OUTPUT_DIR="$OUTPUT_DIR"
export SIM_CENTROIDS_FILE="$CENTROIDS_FILE"
export SIM_SCENARIO_FILE="$SCENARIO_FILE"
export SIM_INCLUDE_SPATIAL="$INCLUDE_SPATIAL"
export R_MODULE="$R_MODULE"

Rscript --vanilla cluster_scenario_list.R
SCENARIO_COUNT=$(wc -l < "$SCENARIO_FILE")
SCENARIO_CSV=$(paste -sd, "$SCENARIO_FILE")
if [[ "$SCENARIO_COUNT" -lt 1 ]]; then
  echo "ERROR: no scenarios were selected." >&2
  exit 1
fi

if grep -q '_spatial$' "$SCENARIO_FILE" && [[ ! -r "$CENTROIDS_FILE" ]]; then
  echo "ERROR: spatial scenarios were selected but centroids are unavailable: $CENTROIDS_FILE" >&2
  exit 1
fi

# Fail before submitting jobs if packages, inputs or mathematical checks are not ready.
Rscript --vanilla run.R check \
  --profile "$PROFILE" \
  --run-id "$RUN_ID" \
  --replicates "$REPLICATES" \
  --seed "$SEED" \
  --workers "$CPUS_PER_TASK" \
  --scenarios "$SCENARIO_CSV" \
  --centroids "$CENTROIDS_FILE" \
  --output-dir "$OUTPUT_DIR"

ARRAY_JOB_ID=$(sbatch --parsable \
  --account="$ACCOUNT" \
  --array="1-${SCENARIO_COUNT}%${MAX_CONCURRENT}" \
  --cpus-per-task="$CPUS_PER_TASK" \
  --mem-per-cpu="$MEM_PER_CPU" \
  --time="$WALLTIME" \
  --export=ALL \
  "$PROJECT_DIR/run_cluster_scenario.sbatch")

COLLECT_JOB_ID=$(sbatch --parsable \
  --account="$ACCOUNT" \
  --dependency="afterany:${ARRAY_JOB_ID}" \
  --export=ALL \
  "$PROJECT_DIR/collect_cluster_results.sbatch")

echo "Run ID: $RUN_ID"
echo "Scenarios: $SCENARIO_COUNT"
echo "Array job: $ARRAY_JOB_ID (maximum $MAX_CONCURRENT concurrent; $CPUS_PER_TASK CPUs each)"
echo "Collector job: $COLLECT_JOB_ID"
echo "Scenario list: $SCENARIO_FILE"
echo "Combined results: $OUTPUT_DIR/${RUN_ID}__combined"
