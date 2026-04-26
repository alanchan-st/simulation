# Test-negative design vaccine-effectiveness simulation code

This repository contains the core R code used for the Monte Carlo simulation study:

**Choosing Confounding-Control Methods for Vaccine Effectiveness Studies Using the Test-Negative Design**

The code is intentionally compact. It keeps only the essential components needed to inspect and reproduce the simulation design:

1. simulation parameters and scenario grids;
2. data-generating mechanism and calibration routines;
3. analysis methods for the four target estimands;
4. main-simulation and sensitivity-analysis runners.

Non-essential worker-detection, logging, checkpointing, and compatibility fallback code has been removed.

## Required R packages

```r
install.packages(c("data.table", "MatchIt", "survival"))
```

## Repository structure

```text
R/00_settings.R                 # global parameters, scenario grids, covariate sets, strategy catalog
R/01_data_generation.R          # DGP, calibration, test-negative sampling, true effects
R/02_analysis_methods.R         # MLR, standardization, PS/DRS/exact matching, summary metrics
R/03_run_main_simulation.R      # main simulation runner
R/04_run_sensitivity_simulation.R # sensitivity-analysis runner
run_main.R                      # executes the full main simulation
run_sensitivity.R               # executes the sensitivity analyses
```

## Running the simulations

From the repository root:

```r
source("run_main.R")
source("run_sensitivity.R")
```

The default settings reproduce the manuscript-scale runs:

- `n = 50000` generated individuals per repetition;
- `reps = 1000` for the main simulation;
- `reps = 500` for sensitivity analyses;
- 500 main scenarios from 4 covariate structures × 5 vaccination coverage levels × 5 target-virus infection risks × 5 vaccine-effectiveness settings.

The outputs are written to `results/` as `.rds` and `.csv` files.

For a local code check, reduce `config$n`, `config$reps`, and `config$calibration_n` inside `run_main.R` or `run_sensitivity.R` before running the full design.
