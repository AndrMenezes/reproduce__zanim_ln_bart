
# Simulation: Recovering nonlinear covariate effects with structural zeros

This tutorial provides guidelines for reproducing the second scenario
(Section 3.2) considered in the simulation studies of the paper
[“Bayesian nonparametric models for zero-inflated count-compositional
data using ensembles of regression
trees”](https://arxiv.org/abs/2601.08067)

In this simulation, the goal is to evaluate the performance of the
proposed ZANIM-BART and ZANIM-LN-BART models and the ZIDM-reg model of
[Koslovsky
(2023)](https://academic.oup.com/biometrics/article/79/4/3239/7589504)
under a misspecified data generating process.

# Setup

We begin by loading the required packages.

``` r
library(ZIDM)
library(zanicc)
library(ggplot2)
library(cowplot)
# library(scoringRules)
# library(xtable)
# library(latex2exp)

# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)
# Path to save results
path_res <- "./results_scenario_2/"
```

Next, we define a set of auxiliary functions that will be used
throughout the simulations.

``` r
compute_parms_metrics <- function(true_thetas, true_zetas, true_varthetas,
                                  draws_thetas, draws_zetas, draws_varthetas) {

  kl_theta <- zanicc::compute_kl_simplex(true_values = true_thetas,
                                         draws = draws_thetas)
  kl_zeta <- rowMeans(zanicc::compute_kl_prob(true_values = true_zetas,
                                              draws = draws_zetas))
  frob_theta <- zanicc::compute_frob(true_values = true_thetas,
                                     draws = draws_thetas)
  frob_zeta <- zanicc::compute_frob(true_values = true_zetas, draws = draws_zetas)
  frob_vartheta <- zanicc::compute_frob(true_values = true_varthetas,
                                        draws = draws_varthetas)
  data.frame(frob_theta = frob_theta, frob_zeta = frob_zeta, kl_theta = kl_theta, 
             kl_zeta = kl_zeta, frob_vartheta = frob_vartheta)
}
```

# Simulate data

We then simulate the data used in the paper.

``` r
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
    eta_alpha[, j] <- eta_alpha[, j] + sin(2 * pi * X[, idx_alpha[2L]]) 
    + X[, idx_alpha[2L]]^2
    eta_zeta[, j] <- eta_zeta[, j] + sin(2 * pi * X[, idx_zeta[2L]]) 
    + X[, idx_zeta[2L]]^2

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
    p <- alpha / sum(alpha)
    ld <- stats::rgamma(n = d, shape = tau*alpha, rate = 1.0)
    ld <- pmax(ld, 1e-10)
    true_thetas[i, ] <- ld / sum(ld)
    Z[i, ] <- stats::rbinom(n = d, size = 1, prob = 1.0 - true_zetas[i, ])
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
  list(Y = Y, X = X, Z = Z, true_thetas = true_thetas,
       true_varthetas = true_varthetas, true_zetas = true_zetas,
       covariates_counts = covariates_counts, covariates_zi = covariates_zi)
}

set.seed(1212)
n_samples <- c(100L, 500L, 1000L)
a0 <- 0.01
d <- 20L
p <- 6L
n_trials <- sample(seq.int(1000L, 5000L), max(n_samples), replace = TRUE)
list_data <- sim_data(n_sample = max(n_samples), n_trials = n_trials, d = d,
                      p = p, a0 = a0)
saveRDS(object = list_data, file = file.path(path_res, "list_sim_data.rds"))
```

# Posterior computation

Load the data and define MCMC and model settings.

``` r
list_data <- readRDS(file = file.path(path_res, "list_sim_data.rds"))
d <- ncol(list_data$Y)
# MCMC and model settings
NDPOST <- 5000L
NSKIP <- 5000L
NTREES_THETA <- 200L
NTREES_ZETA <- 200L
Q_FACTORS <- zanicc:::.ledermann(q = d - 1)
```

The code above runs the MCMC algorithms of the different models across
the sample sizes $\{100, 500, 1000\}$. For each scenario, we saved the
following outputs in the folder `results_scenario_2`: the fitted model
object (`mod_{model_name}__{sample_size}.rds`), the FROB and KL metrics
(`metrics_{model_name}.txt`) and the rank probability score
(`rps_{model_name}.txt`), computed using the function
`{scoringRules::crps_sample}`.

Because this simulation is time consuming, we provide the relevant
results directly in the folder `results_scenario_2`.

## ZANIM-BART

``` r
for (k in seq_along(n_samples)) {

  cat("########### Fitting ZANIM-BART, n_sample=", n_samples[k], "\n\n\\n")

  # Select the data
  n_sample_curr <- n_samples[k]
  idx <- seq_len(n_sample_curr)
  Y <- list_data$Y[idx, ]
  Z <- list_data$Z[idx, ]
  X <- list_data$X[idx, ]
  n_trials_cur <- rowSums(Y)
  true_thetas <- list_data$true_thetas[idx, ]
  true_varthetas <- list_data$true_varthetas[idx, ]
  true_zetas <- list_data$true_zetas[idx, ]
  # Relative abundances
  Y_rel <- sweep(Y, MARGIN = 1, STATS = rowSums(Y), FUN = "/")

  # Fit the model
  mod <- ZANIMBART$new(Y = Y, X_theta = X, X_zeta = X)
  mod$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                      ndpost = NDPOST, nskip = NSKIP, update_sigma_theta = TRUE,
                      keep_draws = TRUE, sparse = rep(FALSE, 2))
  mod$RunMCMC()
  saveRDS(object = mod,
          file = file.path(path_res, paste0("mod_zanim__", n_sample_curr, ".rds")))

  # Compute the metrics
  df <- compute_parms_metrics(true_thetas = true_thetas, true_zetas = true_zetas,
                              true_varthetas = true_varthetas,
                              draws_thetas = mod$draws_theta,
                              draws_zetas = mod$draws_zeta,
                              draws_varthetas = mod$draws_abundance)
  df$sample_size <- n_sample_curr
  write.table(x = df, file = file.path(path_res, "metrics_zanim.txt"),
              append = TRUE, row.names = FALSE, col.names = FALSE)

  # Get the posterior-predictive
  y_ppc <- mod$GetPosteriorPredictive(in_sample = TRUE)
  y_ppc <- sweep(y_ppc, MARGIN = c(1, 2),
                 STATS = apply(y_ppc, c(1, 2), sum), FUN = "/")

  # Compute RPS
  rps <- vector(mode = "numeric", d)
  for (j in seq_len(d)) {
    rps[j] <- mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc[,,j])))
  }
  write.table(x = data.frame(rps = rps, category = seq_len(d),
                             sample_size = n_sample_curr),
              file = file.path(path_res, "rps_zanim.txt"),
              append = TRUE, row.names = FALSE, col.names = FALSE)
}
```

## ZANIM-LN-BART

``` r
for (k in seq_along(n_samples)[-1L]) {

  cat("########### Fitting ZANIM-LN-BART, n_sample=", n_samples[k], "\n\n\\n")

  # Select the data
  n_sample_curr <- n_samples[k]
  idx <- seq_len(n_sample_curr)
  Y <- list_data$Y[idx, ]
  Z <- list_data$Z[idx, ]
  X <- list_data$X[idx, ]
  n_trials_cur <- rowSums(Y)
  true_thetas <- list_data$true_thetas[idx, ]
  true_varthetas <- list_data$true_varthetas[idx, ]
  true_zetas <- list_data$true_zetas[idx, ]
  # Relative abundances
  Y_rel <- sweep(Y, MARGIN = 1, STATS = n_trials_cur, FUN = "/")

  # # Fit the model
  mod <- ZANIMLogNormalBART$new(Y = Y, X_theta = X, X_zeta = X)
  mod$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                ndpost = NDPOST, nskip = 3*NSKIP, covariance_type = 3L,
                shape_lsphis = 2.0, a1_gs = 1.5, a2_gs = 2.8,
                q_factors = Q_FACTORS, update_sigma_theta = TRUE,
                keep_draws = TRUE, sparse = rep(FALSE, 2))
  mod$RunMCMC()
  saveRDS(object = mod,
          file = paste0("mod_zanim_ln_mgp__", n_sample_curr, ".rds"))

  # Compute the metrics
  df <- compute_parms_metrics(true_thetas = true_thetas, true_zetas = true_zetas,
                              true_varthetas = true_varthetas,
                              draws_thetas = mod$draws_theta,
                              draws_zetas = mod$draws_zeta,
                              draws_varthetas = mod$draws_abundance)
  df$sample_size <- n_sample_curr
  write.table(x = df, file = file.path(path_res, "metrics_zanim_ln_mgp.txt"),
              append = TRUE, row.names = FALSE, col.names = FALSE)

  # Get the posterior-predictive
  y_ppc <- mod$GetPosteriorPredictive(in_sample = TRUE)
  y_ppc <- sweep(y_ppc, MARGIN = c(1, 2),
                 STATS = apply(y_ppc, c(1, 2), sum), FUN = "/")

  # Compute RPS
  rps <- vector(mode = "numeric", d)
  for (j in seq_len(d)) {
    rps[j] <- mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc[,,j])))
  }
  write.table(x = data.frame(rps = rps, category = seq_len(d),
                             sample_size = n_sample_curr),
              file = file.path(path_res, "rps_zanim_ln_mgp.txt"),
              append = TRUE, row.names = FALSE, col.names = FALSE)
}
```

## ZIDM-reg

``` r
for (k in seq_along(n_samples)) {

  cat("########### Fitting ZIDM-reg, n_sample=", n_samples[k], "\n \n \n")

  # Select the data
  n_sample_curr <- n_samples[k]
  idx <- seq_len(n_sample_curr)
  Y <- list_data$Y[idx, ]
  Z <- list_data$Z[idx, ]
  X <- list_data$X[idx, ]
  n_trials_cur <- rowSums(Y)
  true_thetas <- list_data$true_thetas[idx, ]
  true_varthetas <- list_data$true_varthetas[idx, ]
  true_zetas <- list_data$true_zetas[idx, ]
  # Relative abundances
  Y_rel <- sweep(Y, MARGIN = 1, STATS = n_trials_cur, FUN = "/")

  # ZIDM
  ff <- file.path(path_res, paste0("mod_zidm__", n_sample_curr, ".rds"))
  mod_zidm <- ZIDM::ZIDMbvs_R(Z = Y, X = as.matrix(X), X_theta = as.matrix(X),
                              iterations = 60000L, thin = 10L)
  saveRDS(object = mod_zidm, file = ff)

  # Perform burn-in
  to_rmv <- seq_len(1000L)
  beta_alpha_zidm <- mod_zidm[["beta_gamma"]][, , -to_rmv]
  beta_zeta_zidm <- mod_zidm[["beta_theta"]][, , -to_rmv]
  psis <- mod_zidm$cc[, ,-to_rmv]
  rm(mod_zidm); gc()
  # Compute the linear predictions and map to the parameter space
  ndpost_zidm <- dim(beta_alpha_zidm)[3L]
  alpha_zidm <- theta_zidm <- zeta_zidm <- array(dim = c(n_sample_curr, d,
                                                         ndpost_zidm))
  X_wint <- cbind(1, X)
  for (t in seq_len(ndpost_zidm)) {
    for (j in seq_len(d)) {
      alpha_zidm[,j,t] <- exp(X_wint %*% as.matrix(beta_alpha_zidm[j,,t]))
      zeta_zidm[,j,t] <- stats::plogis(X_wint %*% as.matrix(beta_zeta_zidm[j,,t]),
                                       lower.tail = FALSE)
    }
    theta_zidm[,,t] <- sweep(alpha_zidm[,,t], MARGIN = 1,
                             STATS = rowSums(alpha_zidm[,,t]), FUN = "/")
  }
  vartheta_zidm <- sweep(x = psis, MARGIN = c(1, 3),
                         STATS = apply(psis, c(1, 3), sum), FUN = "/")
  # Compute the metrics
  df <- compute_parms_metrics(true_thetas = true_thetas, true_zetas = true_zetas,
                              true_varthetas = true_varthetas,
                              draws_thetas = theta_zidm,
                              draws_zetas = zeta_zidm,
                              draws_varthetas = vartheta_zidm)
  df$sample_size <- n_sample_curr
  write.table(x = df, file = file.path(path_res, "metrics_zidm.txt"),
              append = TRUE, row.names = FALSE, col.names = FALSE)

  # Get the posterior-predictive
  y_ppc <- array(data = NA_real_, dim = c(ndpost_zidm, n_sample_curr, d))
  for (i in seq_len(n_sample_curr)) {
    for (t in seq_len(ndpost_zidm)) {
      y_ppc[t,i,] <- zanicc::rzanidm(n = 1L, size = n_trials_cur[i],
                                     alpha = alpha_zidm[i,,t],
                                     zeta = zeta_zidm[i,,t])
    }
  }
  saveRDS(object = y_ppc,
          file = file.path(path_res, paste0("yppd_zidm__", n_sample_curr, ".rds")))
  y_ppc <- sweep(y_ppc, MARGIN = c(1, 2),
                 STATS = apply(y_ppc, c(1, 2), sum), FUN = "/")

  rps_zidm <- vector(mode = "numeric", d)
  for (j in seq_len(d)) {
    rps_zidm[j] <- mean(scoringRules::crps_sample(y = Y_rel[, j], 
                                                  dat = t(y_ppc[,,j])))
  }
  write.table(x = data.frame(rps = rps_zidm, category = seq_len(d),
                             sample_size = n_sample_curr),
              file = file.path(path_res, "rps_zidm.txt"), append = TRUE,
              row.names = FALSE, col.names = FALSE)
}
```

# Results \[Figure 3, S.2 and S.3, and Table 1.\]

This section contains code to reproduce the Figure 3, S.2 and S.3 and
Table 1 of the paper. Let us first import the estimated KL divergence
from the simulations.

``` r
data_zanim <- read.table(file.path(path_res, "metrics_zanim.txt"), 
                         header = FALSE)
data_zanimln <- read.table(file.path(path_res, "metrics_zanim_ln_mgp.txt"),
                           header = FALSE)
data_zidm <- read.table(file.path(path_res, "metrics_zidm.txt"), header = FALSE)
colnames(data_zanim) <- colnames(data_zanimln) <- colnames(data_zidm) <- c(
  "frob_theta", "frob_zeta", "kl_theta", "kl_zeta", "frob_vartheta", "sample_size")

ndpost <- table(data_zanim$sample_size)[1L]
data_zidm$iter <- rep(seq_len(ndpost), times = length(unique(data_zidm$sample_size)))
data_zanim$iter <- rep(seq_len(ndpost), times = length(unique(data_zanim$sample_size)))
data_zanimln$iter <- rep(seq_len(ndpost), times = length(unique(data_zanimln$sample_size)))
data_zidm$model <- "ZIDM-reg"
data_zanim$model <- "ZANIM-BART"
data_zanimln$model <- "ZANIM-LN-BART"
data_all <- rbind(data_zanim, data_zanimln, data_zidm)
head(data_all)
#>   frob_theta frob_zeta  kl_theta   kl_zeta frob_vartheta sample_size iter
#> 1   3.046499 10.095125 0.3204058 0.1472992     0.2108738         100    1
#> 2   3.037409 10.244242 0.3182153 0.1505287     0.2322508         100    2
#> 3   3.032752 10.098320 0.3154678 0.1436608     0.2258709         100    3
#> 4   3.040299 10.025304 0.3184373 0.1450276     0.2166035         100    4
#> 5   3.022724  9.946848 0.3219166 0.1414523     0.2191509         100    5
#> 6   3.031368  9.731424 0.3209320 0.1376488     0.2145597         100    6
#>        model
#> 1 ZANIM-BART
#> 2 ZANIM-BART
#> 3 ZANIM-BART
#> 4 ZANIM-BART
#> 5 ZANIM-BART
#> 6 ZANIM-BART
```

The code to reproduce Figure 3., S.2 and S.3 is provided below.

``` r
sample_size <- unique(data_all$sample_size)
for (i in seq_along(sample_size)) {
  n_curr <- sample_size[i]
  cat("Sample size:", n_curr, "\n")
  p_kl_theta <- ggplot(data_all[data_all$sample_size == n_curr, ],
                       aes(x = iter, y = kl_theta)) +
    facet_wrap(~model) +
    geom_line() +
    labs(x = "Iteration (t)", 
         y = latex2exp::TeX("$KL\\left(\\theta^{(t)}\\right)$")) +
    scale_x_continuous(breaks = c(1, seq.int(1000, 5000, by = 1000))) +
    scale_y_continuous(breaks = scales::pretty_breaks(6))
  p_kl_zeta <- ggplot(data_all[data_all$sample_size == n_curr, ],
                      aes(x = iter, y = kl_zeta)) +
    facet_wrap(~model) +
    geom_line() +
    labs(x = "Iteration (t)",
         y = latex2exp::TeX("$KL\\left(\\zeta^{(t)}\\right)$")) +
    scale_x_continuous(breaks = c(1, seq.int(1000, 5000, by = 1000))) +
    scale_y_continuous(breaks = scales::pretty_breaks(6))
  p_grid <- plot_grid(p_kl_theta, p_kl_zeta, ncol = 1, labels = "AUTO")
  
  print(p_grid)
}
#> Sample size: 100
```

![](./figures_scenario_2/plot-kl-1.png)<!-- -->

    #> Sample size: 500

![](./figures_scenario_2/plot-kl-2.png)<!-- -->

    #> Sample size: 1000

![](./figures_scenario_2/plot-kl-3.png)<!-- -->

The code below import the RPS values obtained in the simulations and
reproduce Table 1 of the paper.

``` r
# Import data of RPS
rps_zanim <- read.table(file.path(path_res, "rps_zanim.txt"), header = FALSE)
rps_zanimln <- read.table(file.path(path_res, "rps_zanim_ln_mgp.txt"), 
                          header = FALSE)
rps_zidm <- read.table(file.path(path_res, "rps_zidm.txt"), header = FALSE)
colnames(rps_zanim) <- colnames(rps_zanimln) <- colnames(rps_zidm) <- c(
  "rps", "category", "sample_size")
tail(rps_zidm)
#>           rps category sample_size
#> 55 0.02204273       15        1000
#> 56 0.04542268       16        1000
#> 57 0.02545374       17        1000
#> 58 0.01089280       18        1000
#> 59 0.04197293       19        1000
#> 60 0.02382046       20        1000
rps_zanim$model <- "ZANIM-BART"
rps_zanimln$model <- "ZANIM-LN-BART"
rps_zidm$model <- "ZIDM-reg"
rps_all <- rbind(rps_zanim, rps_zanimln, rps_zidm)

tab <- data.frame(
  sample_size = rep(c(100L, 500L, 1000L), each = 3),
  model = rep(c("ZANIM-BART", "ZANIM-LN-BART", "ZIDM-reg"), times = 3),
  rps = tapply(rps_all$rps, interaction(rps_all$model, rps_all$sample_size), mean),
  kl_theta = tapply(data_all$kl_theta, interaction(data_all$model,
                                                   data_all$sample_size), mean),
  kl_zeta = tapply(data_all$kl_zeta, interaction(data_all$model,
                                                 data_all$sample_size), mean))
tab$sample_size <- c("\\multirow{3}{*}{100}", rep("", 2),
                     "\\multirow{3}{*}{500}", rep("", 2),
                     "\\multirow{3}{*}{1000}", rep("", 2))

print(xtable::xtable(tab, digits = c(0, 0, 0, 4, 4, 4)),
      include.rownames = FALSE, booktabs = TRUE,
      sanitize.text.function = force)
#> % latex table generated in R 4.4.3 by xtable 1.8-4 package
#> % Fri Jan 23 14:26:55 2026
#> \begin{table}[ht]
#> \centering
#> \begin{tabular}{llrrr}
#>   \toprule
#> sample_size & model & rps & kl_theta & kl_zeta \\ 
#>   \midrule
#> \multirow{3}{*}{100} & ZANIM-BART & 0.0145 & 0.2805 & 0.1440 \\ 
#>    & ZANIM-LN-BART & 0.0133 & 0.3088 & 0.1433 \\ 
#>    & ZIDM-reg & 0.0350 & 1.0000 & 0.2989 \\ 
#>   \multirow{3}{*}{500} & ZANIM-BART & 0.0163 & 0.0473 & 0.1013 \\ 
#>    & ZANIM-LN-BART & 0.0158 & 0.0476 & 0.1012 \\ 
#>    & ZIDM-reg & 0.0369 & 1.0151 & 0.3525 \\ 
#>   \multirow{3}{*}{1000} & ZANIM-BART & 0.0161 & 0.0266 & 0.0763 \\ 
#>    & ZANIM-LN-BART & 0.0159 & 0.0277 & 0.0758 \\ 
#>    & ZIDM-reg & 0.0372 & 1.0223 & 0.5341 \\ 
#>    \bottomrule
#> \end{tabular}
#> \end{table}
```
