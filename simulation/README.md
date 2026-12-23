# Simulation code

This folder contains the simulation code for *Functional Direct Binomial
Regression for Right-Censored Competing Risks Data*. It includes the simulation
settings reported in the accepted manuscript but does not include generated
results, checkpoints, tables, or figures.

## Included settings

1. `01_setting1_one_functional.R`: one functional covariate with fitted
   dimension 3.
2. `02_setting2_three_functional.R`: three functional covariates with fitted
   dimensions 3, 2, and 1.
3. `03_setting3_p5.R`: nonzero truncation residual with the primary working
   dimension `p = 5`.
4. `04_setting3_p2_sensitivity.R`: the reported sensitivity analysis with
   working dimension `p = 2`.

The default Monte Carlo design uses 500 replications, sample sizes 500, 1000,
and 5000, and event-scale parameters 0.02, 0.1, and 0.3. The censoring parameter
is 0.05. Each replication uses a deterministic seed.

## Directory structure

```text
simulation/
├── 01_setting1_one_functional.R
├── 02_setting2_three_functional.R
├── 03_setting3_p5.R
├── 04_setting3_p2_sensitivity.R
├── run_all.R
├── R/
│   ├── data_methods.R
│   ├── dgp_methods.R
│   ├── model_methods.R
│   ├── revision_helpers.R
│   └── sim_methods.R
├── R_multiple/
│   ├── data_methods.R
│   ├── dgp_methods.R
│   ├── model_methods.R
│   ├── revision_helpers.R
│   └── sim_methods.R
└── README.md
```

`R/` supports Settings 1 and 3. `R_multiple/` supports Setting 2.

## Required R packages

Install the following packages before running the code:

```r
install.packages(c(
  "dplyr", "tidyr", "purrr", "tibble", "pracma", "prodlim",
  "survival", "Matrix", "lava", "rlang"
))
```

## Run the simulations

Run one setting from any working directory:

```sh
Rscript 01_setting1_one_functional.R
Rscript 02_setting2_three_functional.R
Rscript 03_setting3_p5.R
Rscript 04_setting3_p2_sensitivity.R
```

Alternatively, run all four settings sequentially:

```sh
Rscript run_all.R
```

The full defaults are computationally intensive. For a quick execution check,
use one replication and one configuration:

```sh
SIM_N_REP=1 SIM_SIZES=500 SIM_SCALES=0.1 Rscript run_all.R
```

The following environment variables may be used without editing the code:

- `SIM_N_REP`: number of Monte Carlo replications;
- `SIM_SIZES`: comma-separated sample sizes;
- `SIM_SCALES`: comma-separated event-scale parameters.

The manuscript defaults are used when these variables are omitted.

## Generated files

Each script creates files under `outputs/` while it runs. These include RDS
checkpoints and CSV summaries. `run_all.R` also records `sessionInfo()`.
The entire `outputs/` directory is excluded by `.gitignore`, so this folder
contains code only.

The scripts use project-relative paths and can be run after cloning or copying
the repository; no user-specific absolute paths are required.
