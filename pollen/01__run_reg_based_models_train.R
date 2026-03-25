rm(list = ls()); gc()
library(zanicc)

# Parse terminal arguments
args <- commandArgs(trailingOnly = TRUE)
MODEL_NAME <- args[1L]

# MODEL_NAME = "dm_reg"

# Creating path to keep the results
path_local <- "./pollen"
model_dir <- file.path(path_local, MODEL_NAME)
dir_draws <- file.path(model_dir, "draws")

if (!dir.exists(dir_draws)) dir.create(dir_draws, recursive = TRUE)

# Load data --------------------------------------------------------------------

chosen_covariates <- c("gdd5", "mtco", "aet.pet")
tmp <- readRDS(file.path(path_local, "data", "pollen_data_train.rds"))
Y <- tmp$Y
X <- cbind(1.0, scale(tmp$X[, chosen_covariates, drop = FALSE]))
rm(tmp); gc()

# MCMC settings
NDPOST <- 5000L
NSKIP <- 5000L

# Run model --------------------------------------------------------------------
res <- zanicc(Y = Y, X_count = X, X_zi = X, model = MODEL_NAME,
              ndpost = NDPOST, nskip = NSKIP, keep_draws = FALSE,
              save_draws = TRUE, dir_draws = dir_draws)


cat("\n", "Elapsed time: ", res$elapsed_time[3L] / 3600, "hour(s)", "\n")

output_dir_train <- file.path(model_dir, "train")
if (!dir.exists(output_dir_train)) dir.create(output_dir_train, recursive = TRUE)

cat("Computing alpha_ij out-sample predictions: \n")
draws_alpha <- predict(res, newdata = X, type = "alpha")
saveRDS(object = draws_alpha, file = file.path(output_dir_train, "alpha_ij.rds"))
cat("\n")

if (MODEL_NAME %in% c("zanidm_reg")) {
  cat("Computing zeta_ij out-sample predictions: \n")
  draws_zeta <- predict(res, newdata = X, type = "zeta")
  saveRDS(object = draws_zeta, file = file.path(output_dir_train, "zeta_ij.rds"))
  cat("\n")
}

cat("Generating posterior-predictive distribution for out-sample data: \n")
if (MODEL_NAME == "dm_reg") {
  y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = rowSums(Y),
               draws_alpha = draws_alpha)
} else {
  y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = rowSums(Y),
               draws_alpha = draws_alpha, draws_zeta = draws_zeta)
  rm(draws_zeta)
}
saveRDS(object = y_rep, file = file.path(output_dir_train, "y_ppc.rds"))
cat("\n")

rm(y_rep, Y, X, draws_alpha); gc()

cat("Predict on the test data\n")

tmp <- readRDS(file.path(path_local, "data", "pollen_data_test.rds"))
X_test <- cbind(1.0, scale(tmp$X[, chosen_covariates, drop = FALSE]))
n_trials_test <- rowSums(tmp$Y)

output_dir_test <- file.path(model_dir, "test")
if (!dir.exists(output_dir_test)) dir.create(output_dir_test, recursive = TRUE)

cat("Computing alpha_ij in-sample predictions: \n")
draws_alpha <- predict(res, newdata = X_test, type = "alpha")
saveRDS(object = draws_alpha, file = file.path(output_dir_test, "alpha_ij.rds"))
cat("\n")

if (MODEL_NAME %in% c("zanidm_reg")) {
  cat("Computing zeta_ij in-sample predictions: \n")
  draws_zeta <- predict(res, newdata = X_test, type = "zeta")
  saveRDS(object = draws_zeta, file = file.path(output_dir_test, "zeta_ij.rds"))
  cat("\n")
}

cat("Generating posterior-predictive distribution for in-sample data: \n")
if (MODEL_NAME == "dm_reg") {
  y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = n_trials_test,
               draws_alpha = draws_alpha)
} else {
  y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = n_trials_test,
               draws_alpha = draws_alpha, draws_zeta = draws_zeta)
}
saveRDS(object = y_rep, file = file.path(output_dir_test, "y_ppc.rds"))
cat("\n")

cat("Saving model: \n")
save_model(res, model_dir = model_dir, file_name = "mod.rds")
rm(res)

gc()
