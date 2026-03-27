rm(list = ls())
library(zanicc)

path_res <- "./simulations/scenario_2/data"
if (!file.exists(path_res)) dir.create(path_res, recursive = TRUE)

# Function to simulate the data ------------------------------------------------
sim_data <- function(n_sample, n_trials, d, p, a0 = 0.01) {
  tau <- (1 - a0) / a0

  # Generate covariates
  X <- matrix(data = stats::rnorm(n_sample * p), ncol = p)

  intercepts_alpha <- stats::runif(d, -2.3, 2.3)
  intercepts_zetas <- stats::runif(d, min = -0.1, max = 1.5)

  # Define the functional form
  covariates_counts <- matrix(data = 0L, nrow = p, ncol = d)
  covariates_zi <- matrix(data = 0L, nrow = p, ncol = d)
  eta_alpha <- eta_zeta <- matrix(nrow = n_sample, ncol = d)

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

  # Generate the counts/data
  true_zetas <- stats::plogis(eta_zeta, lower.tail = FALSE)
  true_varthetas <- true_thetas <- Y <- Z <- matrix(nrow = n_sample, ncol = d)
  for (i in seq_len(n_sample)) {
    alpha <- exp(eta_alpha[i, ])
    # p <- alpha / sum(alpha)
    ld <- stats::rgamma(n = d, shape = tau*alpha, rate = 1.0)
    ld <- pmax(ld, 1e-10)
    true_thetas[i, ] <- ld / sum(ld)
    Z[i, ] <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])
    if (all(Z[i, ] == 0)) {
      Y[i, ] <- 0L
      true_varthetas[i, ] <- 0.0
    } else  {
      ld <- ld * Z[i, ] # spike at zero
      true_varthetas[i, ] <- ld / sum(ld)
      Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i],
                                 prob = true_varthetas[i, ])
    }
  }
  list(Y = Y, X = X, Z = Z, true_thetas = true_thetas,
       true_varthetas = true_varthetas, true_zetas = true_zetas,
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
scenarios <- expand.grid(d = d, p = p)
len_scenarios <- nrow(scenarios)
list_stats <- list()
for (k in seq_len(n_replicas)) {
  for (i in seq_len(len_scenarios)) {
    cat(k, i, "\n")
    n_trials <- sample(seq.int(min_trial, max_trial), n_samples_max, replace = TRUE)
    dat <- sim_data(n_sample = n_samples_max, n_trials = n_trials, d = scenarios$d[i],
                    p = scenarios$p[i], a0 = a0)
    list_stats[[i]] <- cbind(var = apply(dat$Y, 2, var), mean = colMeans(dat$Y),
                             pct_zero = colMeans(dat$Y == 0),
                             di = apply(dat$Y, 2, var) / colMeans(dat$Y),
                             zi_p = apply(dat$Y, 2, zi_p),
                             zi_b = apply(dat$Y, 2, zi_b))
    ff <- paste0("sim_data_zanidm__d", scenarios$d[i], "r", k, ".rds")
    saveRDS(object = dat, file = file.path(path_res, ff))
  }
}

# quantile(dat$true_zetas)
# x11()
# par(mfrow = c(5, 5))
# for (j in seq_len(100)) {
#   id <- which(dat$covariates_counts[, j] == 1)[1L]
#   plot(dat$X[, id], dat$true_thetas[, j])
# }
