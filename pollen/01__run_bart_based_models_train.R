rm(list = ls()); gc()
library(zanicc)

# Parse terminal arguments
args <- commandArgs(trailingOnly = TRUE)
MODEL_NAME <- args[1L]

# MODEL_NAME = "mult_ln_bart"

# Creating path to keep the results
path_local <- "./pollen"
model_dir <- file.path(path_local, MODEL_NAME)
forests_dir <- file.path(model_dir, "forests")

if (!dir.exists(forests_dir)) dir.create(forests_dir, recursive = TRUE)

# Load data --------------------------------------------------------------------

chosen_covariates <- c("gdd5", "mtco", "aet.pet")
tmp <- readRDS(file.path(path_local, "data", "pollen_data_train.rds"))
Y <- tmp$Y
X <- scale(tmp$X[, chosen_covariates, drop = FALSE]);
rm(tmp); gc()

# MCMC and model settings ------------------------------------------------------
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L


# Run model --------------------------------------------------------------------
res <- zanicc(Y = Y, X_count = X, X_zi = X, model = MODEL_NAME,
              ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
              ndpost = NDPOST, nskip = NSKIP, keep_draws = FALSE,
              covariance_type = "fa_mgp", save_trees = TRUE,
              forests_dir = forests_dir)


cat("\n", "Elapsed time: ", res$elapsed_time[3L] / 3600, "hour(s)", "\n")

cat("Saving model: \n")
save_model(res, model_dir = model_dir, file_name = "mod.rds")
rm(res); gc()
cat("\n")

# if (TRUE) {

cat("Load model: \n")
res <- load_model(model_dir = model_dir, file_name = "mod.rds")
cat("\n")

output_dir_train <- file.path(model_dir, "train")
if (!dir.exists(output_dir_train)) dir.create(output_dir_train, recursive = TRUE)

cat("Computing theta_ij in-sample predictions: \n")
predict(res, newdata = X, load = FALSE, output_dir = output_dir_train)
cat("\n")

if (MODEL_NAME %in% c("zanim_bart", "zanim_ln_bart")) {
  cat("Computing zeta_ij in-sample predictions: \n")
  predict(res, newdata = X, load = FALSE, type = "zeta", output_dir = output_dir_train)
  cat("\n")
}

cat("Generating posterior-predictive distribution for in-sample data: \n")
y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = rowSums(Y),
             n_pred = nrow(Y), batch_size = 100L, output_dir = output_dir_train)
saveRDS(object = y_rep, file = file.path(output_dir_train, "y_ppc.rds"))
cat("\n")



cat("Predict on the test data")

tmp <- readRDS(file.path(path_local, "data", "pollen_data_test.rds"))
X_test <- scale(tmp$X[, chosen_covariates, drop = FALSE])
n_trials_test <- rowSums(tmp$Y)

output_dir_test <- file.path(model_dir, "test")
if (!dir.exists(output_dir_test)) dir.create(output_dir_test, recursive = TRUE)

cat("Computing theta_ij out-sample predictions: \n")
predict(res, newdata = X_test, load = TRUE, output_dir = output_dir_test)
cat("\n")

if (MODEL_NAME %in% c("zanim_bart", "zanim_ln_bart")) {
  cat("Computing zeta_ij out-sample predictions: \n")
  predict(res, newdata = X_test, load = FALSE, type = "zeta", output_dir = output_dir_test)
  cat("\n")
}

cat("Generating posterior-predictive distribution for out-sample data: \n")
y_rep <- ppd(res, relative = FALSE, in_sample = FALSE, n_trials = n_trials_test,
             n_pred = nrow(X_test), batch_size = 100L, output_dir = output_dir_test)
saveRDS(object = y_rep, file = file.path(output_dir_test, "y_ppc.rds"))
cat("\n")

# }

gc()
