rm(list = ls()); gc()
library(zanicc)

# Creating path to keep the results
path_local <- "./pollen"
time_id <- format(Sys.time(), "%Y-%b-%d-%X")
path_results <- file.path(path_local, time_id)

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# Load data
chosen_covariates <- c("gdd5", "mtco", "aet.pet")
data("pollen_climate", package = "zanicc")
chosen_idx <- sample.int(nrow(pollen_climate$Y), 1000L)
Y <- pollen_climate$Y[chosen_idx, ]
X <- pollen_climate$X[chosen_idx, chosen_covariates, drop = FALSE]


# MCMC and model settings
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 10000L
NSKIP <- 0L
NCHAIN <- 2L

indices <- sample.int(nrow(Y), 10L)

draws_a_lambda_hyperprior  <- vector(mode = "list", length = NCHAIN)
draws_vartheta <- vector(mode = "list", length = NCHAIN)
draws_theta <- vector(mode = "list", length = NCHAIN)
draws_zeta <- vector(mode = "list", length = NCHAIN)
draws_chol_Sigma_V <- vector(mode = "list", length = NCHAIN)

# Run multiple chains
res <- lapply(seq_len(NCHAIN), function(k) {
  cat(k, "of", NCHAIN, "\n")
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          covariance_type = "fa_mgp")
  zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)
  mln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "mln_bart",
                     ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                     keep_draws = TRUE, covariance_type = "fa_mgp")
  ml_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "ml_bart",
                    ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                    keep_draws = TRUE)
  # Saving draws
  draws_a_lambda_hyperprior[[k]] <- cbind(ml_bart = ml_bart$draws_a_lambda_hyperprior,
                                             mln_bart = mln_bart$draws_a_lambda_hyperprior,
                                             zanim_bart = zanim_bart$draws_a_lambda_hyperprior,
                                             zanim_ln_bart = zanim_ln_bart$draws_a_lambda_hyperprior)
  draws_vartheta[[k]] <- list(mln_bart = mln_bart$draws_vartheta[indices,,],
                              zanim_bart = zanim_bart$draws_vartheta[indices,,],
                              zanim_ln_bart = zanim_ln_bart$draws_vartheta[indices,,])
  draws_theta[[k]] <- list(ml_bart = ml_bart$draws_theta[indices,,],
                           mln_bart = mln_bart$draws_theta[indices,,],
                           zanim_bart = zanim_bart$draws_theta[indices,,],
                           zanim_ln_bart = zanim_ln_bart$draws_theta[indices,,])
  draws_zeta[[k]] <- list(zanim_bart = zanim_bart$draws_zeta[indices,,],
                          zanim_ln_bart = zanim_ln_bart$draws_zeta[indices,,])
  draws_chol_Sigma_V[[k]] <- list(mln_bart = mln_bart$draws_chol_Sigma_V,
                                  zanim_ln_bart = zanim_ln_bart$draws_chol_Sigma_V)

})

saveRDS(object = draws_a_lambda_hyperprior,
        file = file.path(path_results, "draws_a_lambda_hyperprior.rds"))
saveRDS(object = draws_theta, file = file.path(path_results, "draws_theta.rds"))
saveRDS(object = draws_vartheta, file = file.path(path_results, "draws_vartheta.rds"))
saveRDS(object = draws_zeta, file = file.path(path_results, "draws_zeta.rds"))
saveRDS(object = draws_chol_Sigma_V,
        file = file.path(path_results, "draws_chol_Sigma_V.rds"))

gc()
