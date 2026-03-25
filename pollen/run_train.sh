#!/bin/bash

echo "Running mult_bart"
Rscript ./pollen/01__run_bart_based_models_train.R mult_bart

echo "Running mult_ln_bart"
Rscript ./pollen/01__run_bart_based_models_train.R mult_ln_bart

echo "Running zanim_bart"
Rscript ./pollen/01__run_bart_based_models_train.R zanim_bart

echo "Running zanim_ln_bart"
Rscript ./pollen/01__run_bart_based_models_train.R zanim_ln_bart

echo "Running dm_reg"
Rscript ./pollen/01__run_reg_based_models_train.R dm_reg

echo "Running zanidm_reg"
Rscript ./pollen/01__run_reg_based_models_train.R zanidm_reg
