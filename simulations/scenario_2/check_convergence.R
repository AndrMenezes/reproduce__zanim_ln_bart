rm(list = ls())
library(zanicc)
library(ggplot2)


DGP <- "zanidm"
DIMENSION <- 20L
REPLICA <- 1L
NDPOST <- 10000L
NCHAIN <- 1L
N_SAMPLES <- 1000L

dir_local <- "./simulations/scenario_2"
dir_data <- file.path(dir_local, "data")
dir_res <- file.path(dir_local, sprintf("results/%s_d=%i_n=%i", DGP, DIMENSION, N_SAMPLES))
if (!dir.exists(dir_res)) dir.create(dir_res, recursive = TRUE)

# Load data

ff <- file.path(dir_data, sprintf("sim_data_%s__d=%i_r=%i.rds", DGP, DIMENSION, REPLICA))
dat <- readRDS(file = ff)
idx <- seq_len(N_SAMPLES)
Y <- dat$Y[idx, ]
X <- dat$X[idx, ]
true_thetas <- dat$true_thetas[idx, ]
true_varthetas <- dat$true_varthetas[idx, ]
true_zetas <- dat$true_zetas[idx, ]
d <- ncol(Y)

# Fit model
mod1 <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
               nskip = 0L, ndpost = NDPOST, ntrees_zeta = 100L,
               ntrees_theta = 100L, keep_draws = TRUE,
               update_leaves_shift = FALSE)
mod2 <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
               nskip = 0L, ndpost = NDPOST, ntrees_zeta = 100L,
               ntrees_theta = 100L, keep_draws = TRUE,
               update_leaves_shift = TRUE)

# Check convergence
set.seed(1212)
indices <- sample.int(nrow(Y), 4)

# Population-level count probabilities
for (i in indices) {
  cat(i, "\n")
  # Organise data
  list_data <- list()
  for (j in seq_len(d)) {
    list_data[[j]] <- data.frame(iter = rep(1:NDPOST, times = 2),
                                 value = c(c(mod1$draws_theta[i, j, ]),
                                           c(mod2$draws_theta[i, j, ])),
                                 taxa = j,
                                 shift = rep(c(FALSE, TRUE), each = NDPOST))
  }
  data_ <- do.call(rbind, list_data)
  # Plotting
  p <- ggplot(data_, aes(x = iter, y = value, col = factor(shift))) +
    facet_wrap(~taxa, scales = "free_y") +
    geom_line(alpha = 0.6) +
    # geom_vline(xintercept = 5000L) +
    # scale_y_continuous(limits = c(0, 1)) +
  labs(x = "Iteration", y = expression(theta[ij]), col = "")
  # Saving
  cowplot::save_plot(filename = file.path(dir_res, sprintf("theta_i=%i.png", i)),
                     plot = p, bg = "white", base_height = 10)
}

# Autocorrelation
for (i in indices) {
  cat(i, "\n")
  # Organise data and calculate autocorrelation
  list_data <- list()
  for (j in seq_len(d)) {
    x1 <- mod1$draws_theta[i, j, ]
    x2 <- mod2$draws_theta[i, j, ]
    acf1 <- acf(x1, plot = FALSE, lag.max = 200L)
    acf2 <- acf(x2, plot = FALSE, lag.max = 200L)
    list_data[[j]] <- data.frame(
      lag = rep(as.numeric(acf1$lag)[-1], times = 2L),
      acf = c(as.numeric(acf1$acf)[-1], as.numeric(acf2$acf)[-1]),
      taxa = j,
      shift = rep(c(FALSE, TRUE), each = 200L))
  }
  data_ <- do.call(rbind, list_data)
  # Approximate significance bounds
  bound <- 1.96 / sqrt(NDPOST)
  # Plotting
  p <- ggplot(data_, aes(x = lag, y = acf, col = shift)) +
    facet_wrap(~taxa, scales = "free_y") +
    geom_point() +
    geom_line(linetype = "dashed") +
    geom_hline(yintercept = 0, colour = "black") +
    # geom_hline(yintercept = c(-bound, bound),
    #            linetype = "dashed", colour = "grey50") +
    # geom_segment(aes(xend = lag, y = 0, yend = acf)) +
    labs(x = "Lag", y = expression(ACF(theta[ij])))

  # Saving
  cowplot::save_plot(filename = file.path(sprintf("acf_theta_i=%i.png", i)), plot = p,
                     bg = "white", base_height = 10)
}


