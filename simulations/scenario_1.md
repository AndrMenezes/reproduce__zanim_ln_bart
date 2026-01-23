
# Simulation: Recovering nonlinear covariate effects with structural zeros

This tutorial provides guidelines for reproducing the first scenario
(Section 3.1) considered in the simulation studies of the paper
[“Bayesian nonparametric models for zero-inflated count-compositional
data using ensembles of regression
trees”](https://arxiv.org/abs/2601.08067)

This simulation illustrates key features of our methodology and
demonstrates that the ZANIM-BART model can effectively recover the true
compositional and structural zero probabilities when both depend on
covariates through nonlinear functional forms.

# Setup

We begin by loading the required packages.

``` r
library(zanicc)
library(ggplot2)
library(cowplot)
# library(latex2exp)

# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)
```

# Generate data

Now, we simulate the data used in the paper.

``` r
n_sample <- 400L
n_trials <- sample(seq.int(100L, 500L), n_sample, replace = TRUE)
set.seed(1212)
d <- 4L
dof_bs_theta <- 6L
X <- as.matrix(seq(-1, 1, length.out = n_sample))
X1_bs <- splines::bs(X, dof_bs_theta)
betas_theta <- matrix(stats::rnorm(d * dof_bs_theta), dof_bs_theta, d)
betas_theta[1L, ] <- betas_theta[1L, ] - seq(from = 4, to = 0, length.out = d)
eta_theta <- X1_bs %*% betas_theta
eta_zeta <- matrix(nrow = n_sample, ncol = d)
intercept <- c(0.5, 1.0, 1.5, 2.0)
for (j in seq_len(d)) {
  eta_zeta[, j] <- sin(2 * pi * X[, 1L]) + X[, 1L]^2 - intercept[j]
}
true_zetas <- stats::pnorm(eta_zeta)
alphas <- exp(eta_theta)
Y <- Z <- true_thetas <- true_varthetas <- matrix(nrow = n_sample, ncol = d)
for (i in seq_len(n_sample)) {
  z <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])
  is_zero <- z == 0L
  p_ij <- alphas[i, ] / sum(alphas[i, ])
  true_thetas[i, ] <- p_ij
  true_varthetas[i, ] <- z * p_ij / sum(z * p_ij)
  if (all(is_zero)) Y[i, ] <- rep(0L, d)
  else if (sum(is_zero) == d - 1L) {
    Y[i, ] <- rep(0L, d)
    Y[i, !is_zero] <- n_trials[i]
  } else {
    Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i],
                               prob = true_varthetas[i, ])
  }
  Z[i, ] <- z
}
# Organise the data in long format
data_sim <- data.frame(id = rep(seq_len(n_sample), each = d),
                       category = rep(seq_len(d), times = n_sample),
                       x = rep(X[, 1L], each = d),
                       theta = c(t(true_thetas)),
                       zeta = c(t(true_zetas)),
                       total = c(t(Y)), z = c(t(Z)),
                       prop = c(apply(Y, 1L, function(z) z/sum(z))))
data_sim$category_lab <- paste0("j == ", data_sim$category)
```

We inspect the simulate counts plotting the observed composition
$(y_{ij}/N_i)$ alongside the true composition $(\theta_{ij})$ and
structural zeros $(\zeta_{ij})$ probabilities.

``` r
data_sim$prop[which(is.na(data_sim$prop))] <- 0.0
ggplot(data_sim, aes(x = x, y = prop)) +
  facet_wrap(~category_lab, labeller = label_parsed) +
  geom_point(alpha = 0.5, aes(col = "y")) +
  geom_line(aes(y = theta, col = "theta")) +
  geom_line(aes(y = zeta, col = "zeta")) +
  labs(y = latex2exp::TeX(r'(Composition, $y_{ij}/N_i$)'),
       x = expression(x[i]), col = "", fill = "") +
  scale_color_manual(
    breaks = c("y", "theta", "zeta"),
    values = c("y" = "black", "theta" = "blue", "zeta" = "red"),
    labels = c("y" = latex2exp::TeX(r'($y_{ij}/N_i$)'),
               "theta"  = latex2exp::TeX(r'($\theta_{ij}$)'),
               "zeta"   = latex2exp::TeX(r'($\zeta_{ij}$)')))
```

![](./figures_scenario_1/plot-sim-data-1.png)<!-- -->

# Posterior computation

Posterior inference is performed using model-specific R6 classes. Each
model is initialized using the `new` method, the MCMC configuration and
model hyperparameters is specified via `SetupMCMC`, and posterior
sampling is carried out using `RunMCMC`.

``` r
# Number of trees and MCMC settings
NTREES_THETA <- 200L
NTREES_ZETA <- 200L
NDPOST <- 6000L
NSKIP <- 6000L

# ZANIM-BART
mod_zanim <- ZANIMBART$new(Y = Y, X_theta = X, X_zeta = X)
mod_zanim$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                    ndpost = NDPOST, nskip = NSKIP, update_sigma_theta = TRUE,
                    keep_draws = TRUE)
mod_zanim$RunMCMC()

# Multinomial logistic BART
mod_mult <- MultinomialBART$new(Y = Y, X = X)
mod_mult$SetupMCMC(ntrees = NTREES_THETA,
                   ndpost = NDPOST, nskip = NSKIP, update_sigma = TRUE)
mod_mult$RunMCMC()

# ZANIDM-regression
Xwint <- cbind(1, X)
mod_zanidm <- ZANIDMLinearRegression$new(Y = Y, X_alpha = Xwint, X_zeta = Xwint)
mod_zanidm$SetupMCMC(ndpost = NDPOST, nskip = NSKIP)
mod_zanidm$RunMCMC()
```

The time in seconds taken to run the MCMC algorithms for each model is
given in:

``` r
mod_zanim$elapsed_time[3L]
#> elapsed 
#>  95.908
mod_mult$elapsed_time[3L]
#> elapsed 
#>  60.715
mod_zanidm$elapsed_time[3L]
#> elapsed 
#>  11.961
```

# Posterior inference

After running the MCMC algorithms for each model, the posterior
predictions of at the given observed covariates for the compositional
and structural zeros are saved in attributes of the model objects. For
example, the object `mod_zanim` contains the attributes `draws_theta`
and `draws_zeta`, which store posterior draws of $\theta_{ij}$ and
$\zeta_{ij}$, respectively. Posterior summaries of the model predictions
are then obtained using the function `.summarise_draws_3d()` from the
`zanicc` package.

``` r
data_theta_zanim_bart <- zanicc::.summarise_draws_3d(x = mod_zanim$draws_theta)
data_theta_mult_bart <- zanicc::.summarise_draws_3d(x = mod_mult$draws_theta)
data_theta_zanidm <- zanicc::.summarise_draws_3d(x = mod_zanidm$draws_theta)
data_theta_mult_bart$x <- data_theta_zanim_bart$x <- data_theta_zanidm$x <- rep(c(X), times = 4L)
data_theta_zanim_bart$model <- "ZANIM-BART"
data_theta_mult_bart$model <- "multinomial-BART"
data_theta_zanidm$model <- "ZANIDM-reg"
data_theta <- rbind(data_theta_zanim_bart, data_theta_mult_bart, data_theta_zanidm)
data_theta$category_lab <- paste0("j == ", data_theta$category)
```

We now plot the posterior summaries of $\theta_{ij}$ as functions of the
covariate and compare them with the ground-truth values. This
corresponds to Figure 1 in the paper.

``` r
COLORS <- c("#E16A86", "#50A315", "#009ADE")
ggplot(data = data_sim) +
  geom_line(mapping = aes(x = x, y = theta, col = "Truth"),
            linewidth = 0.8) +
  facet_wrap(~category_lab, labeller = label_parsed) +
  geom_rug(data = dplyr::filter(data_sim, total == 0L),
           mapping = aes(y = NA_real_, x = x)) +
  geom_line(data = data_theta, mapping = aes(x = x, y = median, col = model)) +
  geom_ribbon(data = data_theta,
              aes(x = x, ymin = ci_lower, ymax = ci_upper, fill = model),
              alpha = 0.3) +
  labs(y = latex2exp::TeX(r'(Count probabilities, $\theta_{ij}$)'),
       x = expression(x[i]), col = "", fill = "") +
  scale_color_manual(breaks = c("Truth", "multinomial-BART", "ZANIDM-reg", "ZANIM-BART"),
                     values = c("Truth" = "black",
                                "multinomial-BART" = COLORS[1L],
                                "ZANIDM-reg" = COLORS[2L],
                                "ZANIM-BART" = COLORS[3L])) +
  scale_fill_manual(breaks = c("Truth", "multinomial-BART", "ZANIDM-reg", "ZANIM-BART"),
                    values = c("Truth" = "black",
                               "multinomial-BART" = COLORS[1L],
                               "ZANIDM-reg" = COLORS[2L],
                               "ZANIM-BART" = COLORS[3L]))
```

![](./figures_scenario_1/plot-theta-1.png)<!-- -->

Similarly, for the structural zero probabilities $\zeta_{ij}$, we plot
the posterior summaries obtained from ZANIM-BART and ZANIDM-reg as
functions of the covariate, together with the true values. This
corresponds to Figure 2 in the paper.

``` r
data_zeta_zanim_bart <- zanicc::.summarise_draws_3d(x = mod_zanim$draws_zeta)
data_zeta_zanidm <- zanicc::.summarise_draws_3d(x = mod_zanidm$draws_zeta)
data_zeta_zanidm$x <- data_zeta_zanim_bart$x <- rep(c(X), times = 4L)
data_zeta_zanim_bart$category_lab <- data_zeta_zanidm$category_lab <- paste0("j == ", data_zeta_zanim_bart$category)
data_zeta_zanim_bart$model <- "ZANIM-BART"
data_zeta_zanidm$model <- "ZANIDM-reg"
data_zeta <- rbind(data_zeta_zanim_bart, data_zeta_zanidm)

ggplot(data = data_sim) +
  geom_line(mapping = aes(x = x, y = zeta, col = "Truth"),
            linewidth = 0.8) +
  facet_wrap(~category_lab, labeller = label_parsed) +
  geom_rug(data = dplyr::filter(data_sim, total == 0L),
           mapping = aes(y = NA_real_, x = x)) +
  geom_line(data = data_zeta, mapping = aes(x = x, y = median, col = model)) +
  geom_ribbon(data = data_zeta, aes(x = x, ymin = ci_lower, ymax = ci_upper,
                                    fill = model), alpha = 0.3) +
  labs(y = latex2exp::TeX(r'(Zero-inflation probabilities, $\zeta_{ij}$)'),
       x = expression(x[i]), col = "", fill = "") +
  scale_color_manual(breaks = c("Truth", "ZANIDM-reg", "ZANIM-BART"),
                     values = c("Truth" = "black",
                                "ZANIDM-reg" = COLORS[2L],
                                "ZANIM-BART" = COLORS[3L])) +
  scale_fill_manual(breaks = c("Truth", "ZANIDM-reg", "ZANIM-BART"),
                    values = c("Truth" = "black",
                               "ZANIDM-reg" = COLORS[2L],
                               "ZANIM-BART" = COLORS[3L]))
```

![](./figures_scenario_1/plot-zeta-1.png)<!-- -->
