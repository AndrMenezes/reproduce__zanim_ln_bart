rm(list = ls())
library(fido)
library(zanicc)
library(ggplot2)
library(cowplot)

path_local <- "./simulations/scenario_1"
path_results <- file.path(path_local, "results_sim_zanim_ln")

# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)

# Load one replicate of the data ----------------------------------------------------
list_data <- readRDS(file = file.path(path_results, "data.rds"))
Y <- list_data[[1]]$Y
X <- list_data[[1]]$X
nsample <- nrow(Y)
d <- ncol(Y)

# Settings
NCHAIN <- 2L
NDPOST <- 5000L
NSKIP <- 0L
NTREES_THETA <- 100L
NTREES_ZETA <- 100L

# Run multiple chains of the MCMC of ZANIM-LN-BART ----------------------------------

draws_a_lambda_hyperprior <- vector(mode = "list", length = NCHAIN)
draws_theta <- vector(mode = "list", length = NCHAIN)
draws_zeta <- vector(mode = "list", length = NCHAIN)
draws_chol_Sigma_V <- vector(mode = "list", length = NCHAIN)
for (k in seq_len(NCHAIN)) {
  ml_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "ml_bart",
                    ntrees_theta = NTREES_THETA,
                    ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                    v0 = 1.5 / sqrt(2), update_sigma = FALSE)
  mln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "mln_bart",
                     ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                     keep_draws = TRUE,
                     v0 = 1.5 / sqrt(2), update_sigma = FALSE)
  zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                       v0_theta = 1.5 / sqrt(2), update_sigma_theta = FALSE)
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          covariance_type = "fa_mgp",
                          v0_theta = 1.5 / sqrt(2), update_sigma_theta = FALSE)
  ### Saving draws
  # draws_a_lambda_hyperprior[[k]] <- cbind(ml_bart = ml_bart$cpp_obj$sigma_mcmc,
  #                                            mln_bart = mln_bart$cpp_obj$sigma_mcmc,
  #                                            zanim_bart = zanim_bart$draws_a_lambda_hyperprior,
  #                                            zanim_ln_bart = zanim_ln_bart$draws_a_lambda_hyperprior)
  draws_theta[[k]] <- list(ml_bart = ml_bart$draws_theta,
                           mln_bart = mln_bart$draws_theta,
                           zanim_bart = zanim_bart$draws_theta,
                           zanim_ln_bart = zanim_ln_bart$draws_theta)
  draws_zeta[[k]] <- list(zanim_bart = zanim_bart$draws_zeta,
                          zanim_ln_bart = zanim_ln_bart$draws_zeta)
  draws_chol_Sigma_V[[k]] <- list(mln_bart = mln_bart$draws_chol_Sigma_V,
                                  zanim_ln_bart = zanim_ln_bart$draws_chol_Sigma_V)
  ###
}

# saveRDS(object = draws_a_lambda_hyperprior,
#         file = file.path(path_results, "draws_a_lambda_hyperprior_2chains.rds"))
saveRDS(object = draws_theta,
        file = file.path(path_results, "draws_theta_2chains.rds"))
saveRDS(object = draws_zeta,
        file = file.path(path_results, "draws_zeta_2chains.rds"))
saveRDS(object = draws_chol_Sigma_V,
        file = file.path(path_results, "draws_chol_Sigma_V_2chains.rds"))

gc()

models_name <- c("ml_bart", "mln_bart", "zanim_bart", "zanim_ln_bart")
set.seed(44)
indices <- sample.int(n = nsample, 10L)

# Population-level probabilities
draws_theta <- readRDS(file = file.path(path_results, "draws_theta_2chains.rds"))

for (i in indices) {
  cat(i, "\n")
  # Organise data
  list_data <- list()
  for (j in seq_len(d)) {
    list_data[[j]] <- data.frame(iter = rep(rep(1:NDPOST, times = NCHAIN), times = 4),
                                 chain = rep(rep(1:NCHAIN, each = NDPOST), times = 4),
                                 value = c(
                                   unlist(lapply(draws_theta, function(x) x[[1]][i, j, ])),
                                   unlist(lapply(draws_theta, function(x) x[[2]][i, j, ])),
                                   unlist(lapply(draws_theta, function(x) x[[3]][i, j, ])),
                                   unlist(lapply(draws_theta, function(x) x[[4]][i, j, ]))
                                 ),
                                 taxa = j,
                                 model = rep(models_name, each = NDPOST*NCHAIN))
  }
  data_ <- do.call(rbind, list_data)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
    facet_wrap(model~taxa, scales = "free_y") +
    geom_line() +
    # scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Iteration", y = expression(theta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(path_results,
                                          sprintf("theta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}

