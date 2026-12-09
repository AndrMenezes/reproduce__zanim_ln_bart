rm(list = ls())
library(fido)
library(zanicc)
library(ggplot2)
library(cowplot)

path_local <- "./simulations/scenario_1"
path_results <- file.path(path_local, "results_sim_zanim_ln")

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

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
NCHAIN <- 4L
NDPOST <- 10000L
NSKIP <- 0L
NTREES_THETA <- 100L
NTREES_ZETA <- 100L

# Run multiple chains of the MCMC of ZANIM-LN-BART ----------------------------------

draws_sigma_theta_hyperprior  <- vector(mode = "list", length = NCHAIN)
draws_theta <- vector(mode = "list", length = NCHAIN)
draws_zeta <- vector(mode = "list", length = NCHAIN)
draws_chol_Sigma_V <- vector(mode = "list", length = NCHAIN)
for (k in seq_len(NCHAIN)) {
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          covariance_type = "fa_mgp")
  draws_sigma_theta_hyperprior[[k]] <- zanim_ln_bart$sigma_theta_hyperprior
  draws_theta[[k]] <- zanim_ln_bart$draws_theta
  draws_zeta[[k]] <- zanim_ln_bart$draws_zeta
  draws_chol_Sigma_V[[k]] <- zanim_ln_bart$draws_chol_Sigma_V
}

saveRDS(object = draws_sigma_theta_hyperprior,
        file = file.path(path_results, "sigma_theta_hyperprior.rds"))
saveRDS(object = draws_theta,
        file = file.path(path_results, "draws_theta.rds"))
saveRDS(object = draws_zeta,
        file = file.path(path_results, "draws_zeta.rds"))
saveRDS(object = draws_chol_Sigma_V,
        file = file.path(path_results, "draws_chol_Sigma_V.rds"))

gc()

# Population-level probabilities
indices <- sample.int(n = nsample, 10L)
draws_theta <- readRDS(file = file.path(path_results, "draws_theta.rds"))

for (i in indices) {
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
  cowplot::save_plot(filename = file.path(path_results,
                                          sprintf("theta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}


# Population-level structural zero probabilities
draws_zeta <- readRDS(file = file.path(path_results, "draws_zeta.rds"))

for (i in indices) {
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
  cowplot::save_plot(filename = file.path(path_results,
                                          sprintf("zeta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}


# Hyperparameter controlling the shrinkage of the trees
draws_sigma_theta_hyperprior <- readRDS(file = file.path(path_results,
                                                         "sigma_theta_hyperprior.rds"))

data_ <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                    chain = rep(1:NCHAIN, each = NDPOST),
                    value = unlist(draws_sigma_theta_hyperprior))

p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
  geom_line() +
  geom_vline(xintercept = 5000L, linetype = "dashed")
cowplot::save_plot(filename = file.path(path_results, "chains_a_lambda.png"),
                   plot = p, bg = "white", base_height = 8)

post <- matrix(unlist(draws_sigma_theta_hyperprior), ncol = NCHAIN)
post_array <- array(post, dim = c(nrow(post), ncol(post), 1),
                    dimnames = list(NULL, NULL, "a_lambda"))
post_array <- posterior::as_draws(post_array)

posterior::rhat(post_array)
posterior::rhat(post_array[-seq_len(5000),, ])


# Cholesky decomposition of the covariance matrix
draws_chol_Sigma_V <- readRDS(file = file.path(path_results, "draws_chol_Sigma_V.rds"))
length(draws_chol_Sigma_V)
dim(draws_chol_Sigma_V[[1]])
det(draws_chol_Sigma_V[[1]][,,1])
B <- qr.Q(qr(stats::contr.sum(d)))
chains_det <- lapply(draws_chol_Sigma_V, function(x) {
  sapply(seq_len(NDPOST), function(k) det(crossprod(x[,,k])))
})
data_ <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
           chain = rep(1:NCHAIN, each = NDPOST),
           value = unlist(chains_det))

p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
  geom_line()
# Saving
cowplot::save_plot(filename = file.path(path_results, "det_Sigma_V.png"),
                   plot = p, bg = "white", base_height = 8)

