# Compute Canada / Alliance parallel run

The cluster wrapper leaves the scientific code unchanged. It launches one
Slurm array element per scenario. Each element has a unique run ID and uses the
study's built-in PSOCK workers for its 500 independent replications. This avoids
the run-directory lock that correctly prevents two coordinators from writing to
the same manifest and checkpoints.

By default, the wrapper selects the 32 non-spatial scenarios. The registry also
contains 16 spatial scenarios; these are selected only when
`SIM_INCLUDE_SPATIAL=true` and a valid `centroids.csv` is supplied.

## 1. Install packages once on the login node

```bash
cd /path/to/measurement-error-causal-sim/code
export SIM_ACCOUNT=your-allocation-account
module load r/4.5.0
Rscript --vanilla install_cluster_packages.R
```

This creates `library/<R major.minor>` and installs `gbm` and `dbarts`. Do not
copy Windows package binaries to the cluster.

## 2. Run a small non-spatial pilot

```bash
SIM_PROFILE=pilot \
SIM_REPLICATES=2 \
SIM_CPUS_PER_TASK=2 \
SIM_MAX_CONCURRENT=2 \
SIM_SCENARIOS=core_linear_better_q0_r50_iid,core_curved_better_q0_r50_iid \
SIM_RUN_ID=pilot \
bash submit_cluster.sh
```

Inspect the array and collector logs:

```bash
squeue -u "$USER"
sacct -j ARRAY_JOB_ID --format=JobID,State,Elapsed,MaxRSS,ExitCode
cat logs/pm25-sim-ARRAY_JOB_ID_1.err
cat logs/pm25-sim-collect-COLLECT_JOB_ID.out
```

The collector should report `Complete scenarios: 2`. Pilot results verify
execution only and must not be used as simulation evidence.

## 3. Submit the production non-spatial study

```bash
SIM_PROFILE=production \
SIM_REPLICATES=500 \
SIM_CPUS_PER_TASK=4 \
SIM_MAX_CONCURRENT=8 \
SIM_WALLTIME=24:00:00 \
SIM_MEM_PER_CPU=3G \
SIM_RUN_ID=production \
bash submit_cluster.sh
```

This runs at most eight scenarios simultaneously, with four R workers per
scenario: at most 32 worker CPUs at once. Adjust time and memory after examining
the pilot with `sacct`.

Compact combined outputs are written under:

```text
../simulation-results/production__combined/
```

The key files are `cluster_scenario_status.csv`, `performance.csv`,
`paired_comparisons.csv`, and `cluster_summary.txt`. Replicate checkpoints and
large audit exports remain in each `production__SCENARIO` directory.

## Resume

If some tasks time out or fail, submit again with exactly the same run ID and
scientific settings:

```bash
SIM_RUN_ID=production bash submit_cluster.sh
```

Completed compatible checkpoints are validated and skipped. Do not change the
profile, replicate count, seed, source code, R/package versions, or spatial input
while resuming the same run ID.

## Optional spatial scenarios

Only use this if the study will include the prespecified real geographic
centroids:

```bash
SIM_INCLUDE_SPATIAL=true \
SIM_CENTROIDS_FILE=/path/to/centroids.csv \
SIM_RUN_ID=production-all \
bash submit_cluster.sh
```
