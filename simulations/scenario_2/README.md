## Simulations: Scenario 2

This folder contains the code required to reproduce **Scenario 2** from the
simulation studies. Below is a description of each `R` script and its role in the workflow.

- `_models_specification.R`: Defines the models hyperparameters and MCMC settings used across all simulations.

- `_run_models.R`: Provides a wrapper function to fit the models and compute the performance metrics reported in the paper for a given replicate.

- `01__simulate_data_{dist}.R`: Generates synthetic datasets for the scenarios described in the paper.  
  - `dist = "zanidm"`: counts are simulated from the ZANIDM distribution.
  - `dist = "zanim_ln"`: counts are simulated from the ZANIM-LN distribution.

- `02__run_simulations.R`: Entry-point script for running simulations from the terminal. It executes all replicates for a given scenario, specified by:
  - data-generating process (DGP).
  - number of compositional elements (d).
  - sample size (n).  

- `03__generate_tables.R`: Aggregates simulation outputs and generates the tables reported in the paper.

A convenience Bash script, `run_all.sh`, is provided to run the full simulation pipeline.

> **Note:** Running all simulations can be time-consuming, as discussed in the paper.
