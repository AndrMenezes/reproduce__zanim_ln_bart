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
true_varthetas <- list_data[[1]]$true_varthetas
true_thetas <- list_data[[1]]$true_thetas
true_zetas <- list_data[[1]]$true_zetas
nsample <- nrow(Y)
d <- ncol(Y)

# Settings
NCHAIN <- 2L
NDPOST <- 10000L
NSKIP <- 0L
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
LEAVES_SHIFT <- TRUE

# Run multiple chains of the MCMC of ZANIM-LN-BART ----------------------------------

if (file.exists(file.path(path_results, "draws_theta.rds"))) {
  draws_a_lambda_hyperprior <- readRDS(file = file.path(path_results,
                                                        "draws_a_lambda_hyperprior.rds"))
  draws_vartheta <- readRDS(file = file.path(path_results, "draws_vartheta.rds"))
  draws_theta <- readRDS(file = file.path(path_results, "draws_theta.rds"))
  draws_zeta <- readRDS(file = file.path(path_results, "draws_zeta.rds"))
  draws_chol_Sigma_V <- readRDS(file = file.path(path_results, "draws_chol_Sigma_V.rds"))
} else {
  draws_a_lambda_hyperprior <- vector(mode = "list", length = NCHAIN)
  draws_theta <- vector(mode = "list", length = NCHAIN)
  draws_vartheta <- vector(mode = "list", length = NCHAIN)
  draws_zeta <- vector(mode = "list", length = NCHAIN)
  draws_chol_Sigma_V <- vector(mode = "list", length = NCHAIN)
  for (k in seq_len(NCHAIN)) {
    res1 <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                            ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                            ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                            covariance_type = "fa_mgp",
                            update_leaves_shift = TRUE)
    res2 <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                   ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                   ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                   covariance_type = "fa_mgp",
                   update_leaves_shift = FALSE)
    draws_a_lambda_hyperprior[[k]] <- cbind(shift = res1$draws_a_lambda_hyperprior,
                                            noshift = res2$draws_a_lambda_hyperprior)
    draws_vartheta[[k]] <- list(shift = res1$draws_vartheta,
                                noshift = res2$draws_vartheta)
    draws_theta[[k]] <- list(shift = res1$draws_theta,
                             noshift = res2$draws_theta)
    draws_zeta[[k]] <- list(shift = res1$draws_zeta,
                            noshift = res2$draws_zeta)
    draws_chol_Sigma_V[[k]] <- list(shift = res1$draws_chol_Sigma_V,
                                    noshift = res2$draws_chol_Sigma_V)
  }
  saveRDS(object = draws_a_lambda_hyperprior,
          file = file.path(path_results, "draws_a_lambda_hyperprior.rds"))
  saveRDS(object = draws_vartheta,
          file = file.path(path_results, "draws_vartheta.rds"))
  saveRDS(object = draws_theta,
          file = file.path(path_results, "draws_theta.rds"))
  saveRDS(object = draws_zeta,
          file = file.path(path_results, "draws_zeta.rds"))
  saveRDS(object = draws_chol_Sigma_V,
          file = file.path(path_results, "draws_chol_Sigma_V.rds"))
  gc()
}


# Sample some observations
set.seed(1212)
indices <- sample.int(n = nsample, 10L)


# Population-level probabilities ----------------------------------------------------
for (i in indices) {
  cat(i, "\n")
  # Organise data
  aux <- list()
  for (j in seq_len(d)) {
    aux[[j]] <- data.frame(iter = rep(rep(1:NDPOST, times = NCHAIN), 2),
                           chain = rep(rep(1:NCHAIN, each = NDPOST), 2),
                           value = c(
                             unlist(lapply(draws_theta, function(x) x$shift[i, j, ])),
                             unlist(lapply(draws_theta, function(x) x$noshift[i, j, ]))
                            ),
                           shift = rep(c("With shift", "Without shift"), each = NDPOST*NCHAIN),
                           taxa = paste0("j = ", j),
                           true_value = true_thetas[i, j])
  }
  data_ <- do.call(rbind, aux)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
    facet_grid(taxa~shift, scales = "free_y") +
    geom_line(show.legend = FALSE) +
    geom_hline(aes(yintercept = true_value), linetype = "dashed") +
    geom_vline(xintercept = 5000L, linetype = "dotted") +
    # scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Iteration", y = expression(theta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(path_results,
                                          sprintf("theta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 8)
}



# Population-level structural zero probabilities ------------------------------------

for (i in indices) {
  cat(i, "\n")
  # Organise data
  list_data <- list()
  for (j in seq_len(d)) {
    list_data[[j]] <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                                 chain = rep(1:NCHAIN, each = NDPOST),
                                 value = unlist(lapply(draws_zeta, function(x) x$noshift[i, j, ])),
                                 taxa = paste0("j = ", j),
                                 true_value = true_zetas[i, j])
  }
  data_ <- do.call(rbind, list_data)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
    facet_wrap(~taxa, scales = "free_y") +
    geom_line(show.legend = FALSE) +
    geom_hline(aes(yintercept = true_value), linetype = "dashed") +
    geom_vline(xintercept = 5000L, linetype = "dotted") +
    # scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Iteration", y = expression(zeta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(path_results,
                                          sprintf("zeta_i=%i_no.png", i)),
                     plot = p, bg = "white", base_height = 8)
}



# Hyperparameter controlling the shrinkage of the trees -----------------------------

data_ <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                    chain = rep(1:NCHAIN, each = NDPOST),
                    value = unlist(lapply(draws_a_lambda_hyperprior, function(x) x[, 1])))

p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
  geom_line(show.legend = FALSE) +
  geom_vline(xintercept = 5000L, linetype = "dotted") +
  labs(x = "Iteration", y = expression(a[lambda]), col = "")
p
cowplot::save_plot(filename = file.path(path_results, "chains_a_lambda.png"),
                   plot = p, bg = "white", base_height = 8)

post <- matrix(unlist(lapply(draws_a_lambda_hyperprior, function(x) x[, 1])),
               ncol = NCHAIN)
post_array <- array(post, dim = c(nrow(post), ncol(post), 1),
                    dimnames = list(NULL, NULL, "a_lambda"))
post_array <- posterior::as_draws(post_array)

posterior::rhat(post_array)
posterior::rhat(post_array[-seq_len(5000),, ])

# Determinant of Sigma_V ------------------------------------------------------------
B <- qr.Q(qr(stats::contr.sum(d)))
chains_det <- lapply(draws_chol_Sigma_V, function(x) {
  sapply(seq_len(NDPOST), function(k) det(crossprod(x$shift[,,k])))
})
data_ <- data.frame(iter = rep(1:NDPOST, times = NCHAIN),
                    chain = rep(1:NCHAIN, each = NDPOST),
                    value = unlist(chains_det))

p <- ggplot(data_, aes(x = iter, y = value, col = factor(chain))) +
  geom_line(show.legend = FALSE) +
  geom_vline(xintercept = 5000L, linetype = "dotted") +
  labs(x = "Iteration", y = latex2exp::TeX("det($\\Sigma_V$)"), col = "")
p
# Saving
cowplot::save_plot(filename = file.path(path_results, "det_Sigma_V.png"),
                   plot = p, bg = "white", base_height = 8)

