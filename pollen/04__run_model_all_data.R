rm(list = ls()); gc()
library(zanicc)

# Parse terminal arguments
args <- commandArgs(trailingOnly = TRUE)
MODEL_NAME <- args[1L]
# MODEL_NAME <- "zanim_ln_bart"


# Creating path to keep the results
path_local <- "./pollen"
model_dir <- file.path(path_local, MODEL_NAME)
forests_dir <- file.path(model_dir, "all", "forests")

if (!dir.exists(forests_dir)) dir.create(forests_dir, recursive = TRUE)

# Load data
chosen_covariates <- c("gdd5", "mtco", "aet.pet")
data("pollen_data", package = "zanicc")
Y <- pollen_data$Y
X <- pollen_data$X[, chosen_covariates, drop = FALSE]

# MCMC and model settings
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L


# Run model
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


cat("Load model: \n")
res <- load_model(model_dir = model_dir, file_name = "mod.rds")
cat("\n")

output_dir_pred <- file.path(model_dir, "predictions")
if (!dir.exists(output_dir_pred)) dir.create(output_dir_pred, recursive = TRUE)

# Load climate data to compute predictions
X_grid <- as.matrix(readRDS(file = file.path(path_local, "data", "X_3d_buffer.rds")))

cat("Computing theta_ij predictions: \n")
predict(res, newdata = X_grid, load = FALSE, output_dir = output_dir_pred)
cat("\n")

if (MODEL_NAME %in% c("zanim_bart", "zanim_ln_bart")) {
  cat("Computing zeta_ij predictions: \n")
  predict(res, newdata = X_grid, load = FALSE, type = "zeta",
          output_dir = output_dir_pred)
  cat("\n")
}
