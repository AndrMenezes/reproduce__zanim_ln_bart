## Modern pollen-climate data analysis

This folder contains scripts to reproduce the analysis of the modern pollen-climate
data presented in Section 4.
The data is available in the R pacakge `zanicc` through `data("pollen_data", package = "zanicc")`.

The analysis is divided into the following scripts.

- `00__split_data.R`: Loads the full data set and performs a train-test split for subsequent holdout predictive checks.

- `01__run_bart_based_models_train.R` and `01__run_reg_based_models_train.R`: Run MCMC and generate the posterior-predictive distribution for the
for the BART-based models (ZANIM-BART, ZANIM-LN-BART, ML-BART and MLN-BART), and the regression-based models (ZANIDM-reg and DM-reg).

- `02__posterior_predictive_checks.R`: Performs the holdout predictive checks presented in Figure 3 and the QQ-plots given in Figure 4.

- `03__correlation.R`: Compares empirical correlations with the posterior-predictive correlation obtained under the models.

- `04__create_discrete_3d_region.R`: Creates a three-dimensional grid which represents the observed climate sites.

- `05__run_model_all_data.R`: Runs the ZANIM-LN-BART model on the full data set, and computes the predictions of the compositional and structural zero probabilities given the climate covariates values over the three-dimensional grid.

- `06__pdps.R`: Produces the partial dependece plots presented in Figure 5.
