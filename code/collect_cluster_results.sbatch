#!/bin/bash
#SBATCH --job-name=pm25-sim-collect
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%j.out
#SBATCH --error=logs/%x-%j.err

set -euo pipefail

cd "${SIM_PROJECT_DIR:?SIM_PROJECT_DIR is required}"
module load "${R_MODULE:-r/4.5.0}"
export SIM_R_LIBRARY="${SIM_R_LIBRARY:-$SIM_PROJECT_DIR/library/4.5}"

Rscript --vanilla collect_cluster_results.R
