# Simulation code

All simulation source files are in this folder. `run.R` is the only launcher. The registry in `settings.R` defines 48 scenarios (32 with independent proxy error, 16 with spatially dependent proxy error) and six main analyses per scenario; the two nonlinear-calibration sensitivity scenarios also run the prespecified quadratic calibration variants. The default is 500 replicates per scenario. The reported results (`../results/`) cover the 32 scenarios with independent proxy error.

## Estimators and interval construction

- **Naive-BART, Oracle-BART and MI-BART** form the curve and sandwich variance for each retained posterior draw and pool them with Rubin's rules (`bart_curve_pooled` in `bart.R`). The BART local-linear smoothing bandwidth is a fixed design constant, `settings$bart_bandwidth = 0.50`.
- **Naive-GPS, Oracle-GPS and RC-GPS** use matching on the generalized propensity score followed by kernel smoothing (bandwidth 0.30). Intervals come from an m-out-of-n area bootstrap with `m = floor(4 * sqrt(n))` areas per resample (126 of 1000). Tuning (trees, caliper, GPS weight) is fixed at the full-sample selection; each refit re-estimates the GPS, repeats matching and smoothing, and for RC-GPS refits the calibration model. There is no balance gate on the interval (balanced refits are reported as a diagnostic). An interval uses every resample with a finite estimate and needs at least 2 (`boot_min_fraction = 0`).

## Run locally

1. Open a terminal in this folder, or set it as the working directory in RStudio.
2. Install the dependencies once:

   ```r
   install.packages(c("gbm", "dbarts"), repos = "https://cloud.r-project.org")
   ```

   The package checks require `gbm >= 2.2.2` and `dbarts >= 0.9-34`. The code has been run with R 4.3.2 and R 4.6.2. `SIM_R_LIBRARY` can point to another package library.

3. The spatial scenarios need `centroids.csv` in this folder: exactly 1,000 distinct study-area coordinates in numeric `longitude` and `latitude` columns (decimal degrees). Row order defines area IDs. This file is not distributed, and scenarios with independent error do not need it.
4. Edit `config.R` to choose the worker count, output location and scenarios (`scenario_ids = NULL` selects the full registry). Keep one coordinator per run directory.
5. Run:

   ```r
   source("run.R")
   run_study(action = "check")
   result <- run_study()
   ```

   or from a terminal:

   ```sh
   Rscript --vanilla run.R check
   Rscript --vanilla run.R run
   ```

The full study includes substantial bootstrap and MCMC computation. Increasing `workers` distributes jobs across independent R processes, each using one numerical/BART thread; the worker count does not change results. Results are written to `../simulation-results` by default.

## A short execution check

Reduced numerical settings and one scenario with independent error:

```sh
Rscript --vanilla run.R run --profile pilot --replicates 1 --workers 1 --run-id pilot-example --scenarios core_linear_better_q0_r50_iid
```

Pilot output checks execution and saved data only; it is not evidence about bias, coverage or the ranking of methods. `check` runs 26 mathematical and software checks and reports whether the study inputs are ready (missing centroids prevent only the spatial scenarios).

## Reproducibility, resume and summaries

Random numbers come from L'Ecuyer-CMRG streams derived from `seed = 731113`, one stream per replicate, so results do not depend on the worker count or job order. Every finished scenario–replicate job has its own atomic checkpoint; repeating the run command after an interruption skips completed jobs. The manifest freezes settings, scenario definitions, source code, R/package versions and the spatial-input checksum, so changed settings or code require a new run ID.

```sh
Rscript --vanilla run.R summarize
```

regenerates summaries from saved checkpoints without refitting. Check completion counts before interpreting partial runs.

## Outputs

Each run saves its manifest, source snapshots, the scenario registry and one checkpoint per job. Summaries include bias, RMSE, Monte Carlo standard errors, interval availability and coverage denominators, and paired MSE differences. GPS design rejection, execution failure and mathematical nonapplicability are recorded separately.

Generated-data and potential-outcome exports keep the true exposure, the validation mask, the structural outcome uniforms, factual counts and potential counts/rates at all three doses. These audit tables are never passed to the correction estimators.

The spatial scenarios describe correlated exposure measurement error. They keep the same causal outcome model and do not introduce unmeasured spatial confounding or spillovers; iid confidence-interval coverage is not evaluated for them.

For the Slurm cluster wrapper, see `README_CLUSTER.md`. The data-generating mechanism is implemented in `data.R` and `curves.R`, and the parameters of every scenario are in `settings.R` (also exported as `../results/scenario_registry.csv`).
