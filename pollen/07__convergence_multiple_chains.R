rm(list = ls()); gc()
library(zanicc)

# Parse terminal arguments
# args <- commandArgs(trailingOnly = TRUE)
# MODEL_NAME <- args[1L]
MODEL_NAME <- "zanim_ln_bart"

# Creating path to keep the results
path_local <- "./pollen"
time_id <- format(Sys.time(), "%Y-%b-%d-%X")
model_dir <- file.path(path_local, MODEL_NAME, time_id)

if (!dir.exists(model_dir)) dir.create(model_dir, recursive = TRUE)

# Load data
chosen_covariates <- c("gdd5", "mtco", "aet.pet")
data("pollen_climate", package = "zanicc")
# chosen_idx <- sample.int(nrow(pollen_climate$Y), 1000L)
Y <- pollen_climate$Y
X <- pollen_climate$X[, chosen_covariates, drop = FALSE]
nsample <- nrow(Y)
d <- ncol(Y)

# MCMC and model settings
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 10000L
NSKIP <- 0L
NCHAIN <- 2L

indices <- sample.int(nrow(Y), 10L)

draws_a_lambda_hyperprior  <- vector(mode = "list", length = NCHAIN)
draws_theta <- vector(mode = "list", length = NCHAIN)
draws_vartheta <- vector(mode = "list", length = NCHAIN)
draws_zeta <- vector(mode = "list", length = NCHAIN)

# Run multiple chains

for (k in seq_len(NCHAIN)) {
  cat(k, "of", NCHAIN, "\n")
  mod <- zanicc(Y = Y, X_count = X, X_zi = X, model = MODEL_NAME,
                ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                covariance_type = "fa_mgp")
  cat(mod$elpased_time[3L] / 60L, "\n")
  draws_a_lambda_hyperprior[[k]] <- mod$draws_a_lambda_hyperprior
  draws_theta[[k]] <- mod$draws_theta[indices,,]
  draws_vartheta[[k]] <- mod$draws_vartheta[indices,,]
  draws_zeta[[k]] <- mod$draws_zeta[indices,,]
}

saveRDS(object = draws_a_lambda_hyperprior,
        file = file.path(model_dir, "draws_a_lambda_hyperprior.rds"))
saveRDS(object = draws_theta, file = file.path(model_dir, "draws_theta.rds"))
saveRDS(object = draws_vartheta, file = file.path(model_dir, "draws_vartheta.rds"))
saveRDS(object = draws_zeta, file = file.path(model_dir, "draws_zeta.rds"))

gc()



# Population-level probabilities
draws_theta <- readRDS(file = file.path(model_dir, "draws_theta.rds"))

for (i in nrow(draws_theta[[1]])) {
  cat(i, "\n")
  # Organise data
  list_data <- list()
  for (j in seq_len(d)) {
    list_data[[j]] <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                                 chain = rep(1:NCHAIN, each = NDPOST),
                                 value = unlist(lapply(draws_theta, function(x) x[i, j, ])),
                                 taxa = j)
  }
  data_ <- do.call(rbind, list_data)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
    facet_wrap(~taxa, scales = "free_y") +
    geom_line() +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Iteration", y = expression(theta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(model_dir,
                                          sprintf("theta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}


# Population-level structural zero probabilities
draws_zeta <- readRDS(file = file.path(model_dir, "draws_zeta.rds"))

for (i in seq_len(length(indices))) {
  cat(i, "\n")
  # Organise data
  list_data <- list()
  for (j in seq_len(d)) {
    list_data[[j]] <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                                 chain = rep(1:NCHAIN, each = NDPOST),
                                 value = unlist(lapply(draws_zeta, function(x) x[i, j, ])),
                                 taxa = j)
  }
  data_ <- do.call(rbind, list_data)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
    facet_wrap(~taxa, scales = "free_y") +
    geom_line() +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Iteration", y = expression(zeta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(model_dir,
                                          sprintf("zeta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}


# Hyperparameter controlling the shrinkage of the trees
draws_a_lambda_hyperprior <- readRDS(file = file.path(model_dir,
                                                      "draws_a_lambda_hyperprior.rds"))

data_ <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                    chain = rep(1:NCHAIN, each = NDPOST),
                    value = unlist(draws_sigma_theta_hyperprior))

p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
  geom_line() +
  geom_vline(xintercept = 5000L, linetype = "dashed")
cowplot::save_plot(filename = file.path(model_dir, "chains_a_lambda.png"),
                   plot = p, bg = "white", base_height = 8)

post <- matrix(unlist(draws_sigma_theta_hyperprior), ncol = NCHAIN)
post_array <- array(post, dim = c(nrow(post), ncol(post), 1),
                    dimnames = list(NULL, NULL, "a_lambda"))
post_array <- posterior::as_draws(post_array)

posterior::rhat(post_array)
posterior::rhat(post_array[-seq_len(5000),, ])


