rm(list = ls())
library(zanicc)

path_res <- "./simulations/scenario_2/data"
if (!file.exists(path_res)) dir.create(path_res, recursive = TRUE)


# Generate the functional form ------------------------------------------------------

sim_functional_form <- function(n_sample, p, d) {

  # Covariates
  X <- matrix(data = stats::rnorm(n_sample * p), ncol = p)
  # Intercepts
  intercepts_alpha <- stats::runif(d, -2.3, 2.3)
  intercepts_zetas <- stats::runif(d, min = -0.1, max = 1.5)
  # Define the functional form
  covariates_counts <- matrix(data = 0L, nrow = p, ncol = d)
  covariates_zi <- matrix(data = 0L, nrow = p, ncol = d)
  eta_alpha <- eta_zeta <- matrix(nrow = n_sample, ncol = d)
  # Linear predictors
  for (j in seq_len(d)) {
    # Pick one covariate
    idx_alpha <- sample.int(n = p, size = 2L)
    idx_zeta <- sample.int(n = p, size = 2L)

    covariates_counts[idx_alpha, j] <- 1L
    covariates_zi[idx_zeta, j] <- 1L

    # Linear effect
    beta_1_alpha <- sample(seq(0.6 * 2, 0.9 , length = 10) * c(1, -1), 1)
    beta_1_zeta <- sample(seq(0.6 * 2, 0.9, length = 10) * c(1, -1), 1)

    eta_alpha[, j] <- drop(beta_1_alpha %*% X[, idx_alpha[1L]])
    eta_zeta[, j] <- drop(beta_1_zeta %*% X[, idx_zeta[1L]])

    # Second covariate is sinusoid
    eta_alpha[, j] <- eta_alpha[, j] + sin(2 * pi * X[, idx_alpha[2L]]) + X[, idx_alpha[2L]]^2
    eta_zeta[, j] <- eta_zeta[, j] + sin(2 * pi * X[, idx_zeta[2L]]) + X[, idx_zeta[2L]]^2

    # Add interaction between the 2 covariates at both levels of the model
    eta_alpha[, j] <- eta_alpha[, j] + X[, idx_alpha[1L]] * X[, idx_alpha[2L]]
    eta_zeta[, j] <- eta_zeta[, j] + X[, idx_zeta[1L]] * X[, idx_zeta[2L]]

    # Add an intercept term
    eta_alpha[, j] <- intercepts_alpha[j] + eta_alpha[, j]
    eta_zeta[, j] <- intercepts_zetas[j] + eta_zeta[, j]
  }
  # True structural and count probabilities
  zetas <- stats::plogis(eta_zeta, lower.tail = FALSE)
  alphas <- exp(eta_alpha)
  thetas <- alphas / rowSums(alphas)

  list(X = X, true_alphas = alphas, true_thetas = thetas, true_zetas = zetas,
       covariates_counts = covariates_counts, covariates_zi = covariates_zi)
}

# Simulate the data ------------------------------------------------------------

set.seed(1212)
n_replicas <- 6L
min_trial <- 1000L
max_trial <- 5000L
n_samples <- c(200L, 500L, 1000L)
n_samples_max <- max(n_samples)
d <- c(20L, 40L, 100L)
p <- 6L
a0 <- 0.01
tau <- (1 - a0) / a0
scenarios <- expand.grid(d = d, p = p)
len_scenarios <- nrow(scenarios)

for (i in seq_len(len_scenarios)) {
  # Functional form (it should be fixed across the replicates)
  dat_fixed <- sim_functional_form(d = scenarios$d[i], p = scenarios$p[i],
                                   n_sample = n_samples_max)
  # Number of trials (also fixed across the replicates)
  n_trials <- sample(seq.int(min_trial, max_trial), n_samples_max, replace = TRUE)
  # Now, we can simulate several replicates of the counts and vartheta
  for (r in seq_len(n_replicas)) {

    true_varthetas <- Y <- Z <- matrix(nrow = n_samples_max, ncol = scenarios$d[i])
    for (i in seq_len(n_samples_max)) {
      ld <- stats::rgamma(n = scenarios$d[i], shape = tau*dat_fixed$true_alphas[i, ],
                          rate = 1.0)
      ld <- pmax(ld, 1e-10)
      Z[i, ] <- stats::rbinom(n = scenarios$d[i], size = 1L,
                              prob = 1.0 - dat_fixed$true_zetas[i, ])
      if (all(Z[i, ] == 0)) {
        Y[i, ] <- 0L
        true_varthetas[i, ] <- 0.0
      } else  {
        ld <- ld * Z[i, ]
        true_varthetas[i, ] <- ld / sum(ld)
        Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i],
                                   prob = true_varthetas[i, ])
      }
    }
    # We don't need to save X, theta_ij and zeta_ij for all replicates, as they are the
    # same. However, it is easier this way, particularly when fitting the models and
    # computing the metrics
    dat <- list(Y = Y, X = dat_fixed$X, Z = Z, true_thetas = dat_fixed$true_thetas,
                true_zetas = dat_fixed$true_zetas, true_varthetas = true_varthetas)
    # Saving
    ff <- paste0("sim_data_zanidm__d=", scenarios$d[i], "_r=", r, ".rds")
    saveRDS(object = dat, file = file.path(path_res, ff))
  }
}
