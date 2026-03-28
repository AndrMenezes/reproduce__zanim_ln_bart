## Human gut microbiome data analysis

This folder contains scripts to reproduce the analysis of the human gut microbiome
data set from [Wu et al. (2011)](https://www.science.org/doi/10.1126/science.1208344)
presented in the Supplementary Material S.5.

The analysis is divided into two main steps: data processing and drownstream analysis.

- The count matrix is obtained from the R package `miLineage`.
- Covariate information is sourced from the supplementary materials of
[Wu et al. (2011)](https://www.science.org/doi/10.1126/science.1208344).
These tables contain dietary information for the study participants.
Specifically, the following files are required:
  - `1208344tables3.xls`
  - `1208344tables4.xls`

- `data_processing.R`: Loads and processes the raw data, including the count matrix and covariates.
It performs all necessary cleaning and preprocessing steps to prepare the dataset for analysis.

- `main.R`: Runs the full analysis pipeline and reproduces the results reported in the paper.
