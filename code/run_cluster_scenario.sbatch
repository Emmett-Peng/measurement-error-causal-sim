#!/bin/bash
#SBATCH --job-name=pm25-sim
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --output=logs/%x-%A_%a.out
#SBATCH --error=logs/%x-%A_%a.err

set -euo pipefail

cd "${SIM_PROJECT_DIR:?SIM_PROJECT_DIR is required}"
module load "${R_MODULE:-r/4.5.0}"

SCENARIO=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "${SIM_SCENARIO_FILE:?SIM_SCENARIO_FILE is required}")
if [[ -z "$SCENARIO" ]]; then
  echo "ERROR: no scenario for array index ${SLURM_ARRAY_TASK_ID}." >&2
  exit 2
fi

export SIM_R_LIBRARY="${SIM_R_LIBRARY:-$SIM_PROJECT_DIR/library/4.5}"
export OMP_NUM_THREADS=1
export OMP_THREAD_LIMIT=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_DYNAMIC=FALSE
export BLIS_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1

TASK_RUN_ID="${SIM_RUN_ID}__${SCENARIO}"
WORKERS="${SLURM_CPUS_PER_TASK:-1}"

echo "Base run ID: ${SIM_RUN_ID}"
echo "Scenario: ${SCENARIO}"
echo "Scenario run ID: ${TASK_RUN_ID}"
echo "Replicates: ${SIM_REPLICATES}"
echo "Workers: ${WORKERS}"

Rscript --vanilla run.R run \
  --profile "${SIM_PROFILE}" \
  --run-id "${TASK_RUN_ID}" \
  --replicates "${SIM_REPLICATES}" \
  --seed "${SIM_SEED}" \
  --workers "${WORKERS}" \
  --scenarios "${SCENARIO}" \
  --centroids "${SIM_CENTROIDS_FILE}" \
  --output-dir "${SIM_OUTPUT_DIR}"
