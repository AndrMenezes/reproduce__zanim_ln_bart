rm(list = ls())
library(ggplot2)
library(zanicc)

dir_res <- "./simulations/11__scenario_3/data"

# Function to simulate the data ------------------------------------------------
sim_data <- function(n_sample, n_trials, d, p,
                     dist = c("zanim", "zanim_ln", "zanidm"),
                     rho = 0.4, a0 = 0.01) {
  tau <- (1 - a0) / a0

  dist <- match.arg(dist)

  # Generate covariates
  X <- matrix(data = stats::runif(n_sample * p), ncol = p)

  intercepts_alpha <- stats::runif(d, -2.0, -0.5)
  intercepts_zetas <- stats::runif(d, min = -1.5, max = -1.0)

  # Define the functional form
  covariates_counts <- matrix(data = 0L, nrow = p, ncol = d)
  covariates_zi <- matrix(data = 0L, nrow = p, ncol = d)
  eta_alpha <- eta_zeta <- matrix(nrow = n_sample, ncol = d)

  for (j in seq_len(d)) {
    # Pick one covariate
    idx_alpha <- sample.int(n = p, size = 4L)
    idx_zeta <- sample.int(n = p, size = 4L)

    covariates_counts[idx_alpha, j] <- 1L
    covariates_zi[idx_zeta, j] <- 1L

    # Linear effect
    eta_alpha[, j] <- sin(pi * X[, idx_alpha[1L]] * X[, idx_alpha[2L]]) + (X[, idx_alpha[3L]] - 0.5)^3 + X[, idx_alpha[4L]]
    eta_zeta[, j] <- sin(pi * X[, idx_zeta[1L]] * X[, idx_zeta[2L]]) + (X[, idx_zeta[3L]] - 0.5)^3 + X[, idx_zeta[4L]]

    # Add an intercept term
    eta_alpha[, j] <- intercepts_alpha[j] + eta_alpha[, j]
    eta_zeta[, j] <- intercepts_zetas[j] + eta_zeta[, j]
  }

  U <- matrix(0.0, nrow = n_sample, ncol = d)
  if (dist == "zanim_ln") {
    psis <- seq(0.25, 0.30, length.out = d)
    q_factors <- zanicc:::.ledermann(d)
    if (q_factors == 0) q_factors <- d - 1
    # Random effect with factor analytic decomposition
    Gamma <- matrix(data = stats::rnorm(d * q_factors, 0, sd = 0.50), nrow = d,
                    ncol = q_factors)
    Psi <- diag(x = psis, nrow = d, ncol = d)
    true_Sigma_U <- tcrossprod(Gamma) + Psi
    chol_Sigma_U <- chol(true_Sigma_U)
    U <- matrix(nrow = n_sample, ncol = d)
    for (i in seq_len(n_sample)) {
      U[i, ] <- drop(stats::rnorm(n = d) %*% chol_Sigma_U)
    }
  }

  # Generate the counts/data
  true_zetas <- stats::pnorm(eta_zeta)
  true_varthetas <- true_thetas <- Y <- Z <- matrix(nrow = n_sample, ncol = d)
  for (i in seq_len(n_sample)) {
    alpha <- exp(eta_alpha[i, ])
    true_thetas[i, ] <- alpha / sum(alpha)
    z <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])
    while (all(z == 0))
      z <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])

    if (dist == "zanidm") {
      ld <- stats::rgamma(n = d, shape = tau*alpha, rate = 1.0)
      ld <- pmax(ld, 1e-10)
      true_thetas[i, ] <- ld / sum(ld)
      true_varthetas[i, ] <- z * ld / sum(z * ld)
    } else {
      true_varthetas[i, ] <- z * true_thetas[i, ] * exp(U[i, ]) / sum(z * true_thetas[i, ] * exp(U[i, ]))
    }
    #
    Z[i, ] <- z
    Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i],
                               prob = true_varthetas[i, ])
  }
  list(Y = Y, X = X, Z = Z, true_thetas = true_thetas,
       true_varthetas = true_varthetas, true_zetas = true_zetas,
       covariates_counts = covariates_counts, covariates_zi = covariates_zi)
}

# Simulate the data ------------------------------------------------------------

set.seed(1212)
n_replicas <- 6L
min_trial <- 1000L
max_trial <- 10000L
n_samples <- c(200L, 1000L)
d <- c(10L)
p <- c(50L, 100L)
dist <- "zandim"
scenarios <- expand.grid(n = n_samples, d = d, p = p, dist = dist)
len_scenarios <- nrow(scenarios)
for (k in seq_len(n_replicas)) {
  for (i in seq_len(len_scenarios)) {
    cat(k, i, "\n")
    n_trials <- sample(seq.int(min_trial, max_trial), scenarios$n[i], replace = TRUE)
    dat <- sim_data(n_sample = scenarios$n[i], n_trials = n_trials,
                    d = scenarios$d[i], p = scenarios$p[i],
                    dist = as.character(scenarios$dist[i]))
    ff <- sprintf("sim_data_%s__n=%i_d=%i_p=%i_r=%i.rds", scenarios$dist[i],
                  scenarios$n[i], scenarios$d[i], scenarios$p[i], k)
    saveRDS(object = dat, file = file.path(dir_res, ff))
  }
}
