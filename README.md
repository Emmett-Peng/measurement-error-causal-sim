# Causal exposure–response estimation with an error-prone exposure: simulation study

This repository contains the code and results of a simulation study comparing two ways of correcting exposure measurement error when estimating a causal exposure–response function for a continuous exposure. The setting is a PM2.5-type study with area-level Poisson counts and a validation subsample in which the true exposure is observed.

- **Two-stage calibration:** regression calibration followed by generalized propensity score matching (**RC-GPS**; Wu et al. 2019, 2024).
- **Joint imputation:** multiple imputation of the true exposure with BART (**MI-BART**; Josey et al. 2023).

Each method is reported alongside an **Oracle** benchmark (true exposure) and a **Naive** floor (error-prone exposure used as if correct), within the BART and GPS families. The estimands are θ = log μ(7.7) − log μ(5.9), an endpoint contrast with true value 0.09, and Δ, a curvature contrast (0 for log-linear and −0.0128 for curved responses).

## Contents

| Path | Contents |
|---|---|
| `code/` | R code for the full study. `run.R` is the launcher, `settings.R` the scenario registry and `config.R` the execution settings. See `code/README.md`; `code/README_CLUSTER.md` covers the Slurm wrapper. |
| `results/performance.csv` | Performance by scenario, method and estimand: bias, RMSE, Monte Carlo SE, SE/SD ratio, interval yield and coverage. |
| `results/paired_comparisons.csv` | Paired MSE differences between methods within each scenario. |
| `results/scenario_registry.csv` | Parameters of each scenario. |
| `results/scenario_completion.csv` | Planned and completed replicates for each scenario. |

## Design and scope

The results cover 32 scenarios with 500 replicates each (n = 1000 areas and 10% validation unless stated):

- **Core (16):** a 2 × 2 × 2 × 2 factorial of response shape (log-linear, curved), exposure–confounder overlap (better, poorer), confounder curvature in the outcome model (ω = 0 or 0.1; `q0`/`q1` in scenario names) and reliability (0.5, 0.8), with independent classical proxy error.
- **Sensitivity (14):** starting from better overlap, ω = 0 and reliability 0.5, one component is changed at a time: 30% validation, n = 500, n = 2000, Berkson error, a quadratic proxy mean (both corrections fit with and without the quadratic term), a tripled exposure effect, and heteroscedastic proxy error; each for both response shapes.
- **Boundary (2):** zero measurement error, for both response shapes.

The registry in `code/settings.R` also defines 16 core scenarios with spatially dependent proxy error. They need a file of 1,000 study-area coordinates (`centroids.csv`) that is not distributed, and they are not part of the reported results.

GPS intervals require finite estimates in at least 80 of 100 bootstrap draws. Coverage is reported across all completed replicates and among available intervals. In the first measure, a replicate with no interval counts as not covering.

## Reproducing the results

The reported run used R 4.5.0, `gbm` 2.3.1 and `dbarts` 0.9.34. The code requires `gbm >= 2.2.2` and `dbarts >= 0.9-34`.

```sh
cd code
Rscript --vanilla run.R check
```

The check runs 26 mathematical and software checks. A one-replicate pilot run, intended only to confirm that the code executes, is described in `code/README.md`. The full study (16,000 scenario–replicate jobs for the 32 reported scenarios) was run on a Slurm cluster with `code/submit_cluster.sh`, which selects these scenarios by default. Random numbers are derived from `seed = 731113`, one stream per replicate, so results do not depend on the number of workers. `Rscript --vanilla run.R summarize` regenerates the summary tables from the saved replicate checkpoints, which are not included here because of their size.

## References

- Wu X, Braun D, Kioumourtzoglou M-A, Choirat C, Di Q, Dominici F (2019). Causal inference in the context of an error prone exposure: air pollution and mortality. *Annals of Applied Statistics* 13(1):520–547.
- Josey KP, deSouza P, Wu X, Braun D, Nethery R (2023). Estimating a causal exposure response function with a continuous error-prone exposure: a study of fine particulate matter and all-cause mortality. *Journal of Agricultural, Biological and Environmental Statistics* 28:20–41.
- Wu X, Mealli F, Kioumourtzoglou M-A, Dominici F, Braun D (2024). Matching on generalized propensity scores with continuous exposures. *Journal of the American Statistical Association* 119:757–772.
