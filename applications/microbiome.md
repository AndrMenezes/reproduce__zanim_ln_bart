
# Real data illustrations: Human gut microbiome data

This tutorial provides guidelines for reproducing the real data analysis
of human gut microbiome (Section 4.1) of the paper [“Bayesian
nonparametric models for zero-inflated count-compositional data using
ensembles of regression trees”](https://arxiv.org/abs/2601.08067)

We analysed the human gut microbiome data studied by [Wu et
al. (2011)](). The data describe compositional counts of $d=28$
genera-level operational taxonomic units from 16S rRNA sequencing of
$n=98$ individuals, along with $p=97$ standardised dietary covariates
obtained from a food frequency questionnaire. This analysis not only
provides a natural benchmark but also illustrates the novel features of
the ZANIM-BART and ZANIM-LN-BART models.

Our comparative analysis includes the zero-inflated
Dirichlet-multinomial regression (ZIDM-reg) of [Koslovsky
(2023)](https://academic.oup.com/biometrics/article/79/4/3239/7589504),
and the Dirichlet-multinomial regression (DM-reg) model of [Wadsworth et
al (2017)](https://link.springer.com/article/10.1186/s12859-017-1516-0).
The `R` package `ZIDM` is used to fit both the ZIDM-reg and DM-reg
models. Wrapper functions around the `ZIDM::ZIDMbvs_R` and
`ZIDM::DMbvs_R` are written to preprocess the MCMC output of the models
and return standardised results. Functions to compute
posterior-predictive distribution and the log predictive likelihood is
also available for both models in the script `zidm_dm.R`.

# Setup

We begin by loading the required packages.

``` r
library(ZIDM)
library(zanicc)
library(ggplot2)
library(cowplot)
# library(scoringRules)
# library(latex2exp)
# library(forcats)
# library(xtable)
# library(loo)

source("./zidm_dm.R")

# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)
# Path to keep the results
path_results <- "./results_microbiome"
list.files(path = path_results)
#>  [1] "dm.rds"                    "log_like_dm.rds"          
#>  [3] "log_like_zanim_ln_mgp.rds" "log_like_zanim.rds"       
#>  [5] "log_like_zidm.rds"         "ppd_dm.rds"               
#>  [7] "ppd_zanim_ln_mgp.rds"      "ppd_zanim.rds"            
#>  [9] "ppd_zidm.rds"              "zanim_bart.rds"           
#> [11] "zanim_ln_bart_mgp.rds"     "zidm.rds"
```

# Import data

The microbiome data can be load from the `zanicc` package as follows:

``` r
data("microbiome_data", package = "zanicc")
Y <- microbiome_data$Y
X <- microbiome_data$X
d <- ncol(Y)
p <- ncol(X)
n_sample <- nrow(Y)
n_trials <- rowSums(Y)
taxa_names <- colnames(Y)
covariate_names <- colnames(X)
dim(X)
#> [1] 98 97
dim(Y)
#> [1] 98 28
# Check overall proportion of zeros
mean(Y == 0)
#> [1] 0.3261662
```

# Posterior inference

``` r
NTREES_THETA <- 200L
NTREES_ZETA <- 200L
NDPOST <- 8000L
NSKIP <- 20000L
Q_FACTORS <- zanicc:::.ledermann(q = d - 1)
```

In the codes below we perform posterior inference running the MCMC
algorithms of the corresponding models, then we compute the
posterior-predictive distribution and the log-likelihood give the
posterior draws. As this is the more time consuming part, intermediate
results are provided in the folder `results_microbiome`.

``` r
# Run MCMC of ZANIM-BART model
mod_zanim <- ZANIMBART$new(Y = Y, X_theta = X, X_zeta = X)
mod_zanim$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                    ndpost = NDPOST, nskip = NSKIP, update_sigma_theta = TRUE,
                    keep_draws = TRUE, sparse = rep(TRUE, 2),
                    alpha_random = rep(FALSE, 2))
mod_zanim$RunMCMC()
saveRDS(object = mod_zanim, file = "./results_microbiome/zanim_bart.rds")

# Run MCMC of ZANIM-LN-BART model
mod_zanim_ln_mgp <- ZANIMLogNormalBART$new(Y = Y, X_theta = X, X_zeta = X)
mod_zanim_ln_mgp$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP,
                          keep_draws = TRUE, update_sigma_theta = TRUE,
                          sparse = rep(TRUE, 2L),
                          shape_lsphis = 3, a1_gs = 2.1, a2_gs = 3.1,
                          alpha_random = rep(FALSE, 2L), q_factors = Q_FACTORS,
                          alpha_sparse = c(1.0, 1.0), covariance_type = 3L)
mod_zanim_ln_mgp$RunMCMC()
saveRDS(object = mod_zanim_ln_mgp, file = "./results_microbiome/zanim_ln_bart_mgp.rds")

# Run MCMC of ZIDM-reg model
mod_zidm <- fit_zidm(Y, X, X, n_iter = 100000L, n_thin = 10L, n_burnin = 5000L)
saveRDS(object = mod_zidm, file = "./results_microbiome/zidm.rds")

# Run MCMC of DM-reg model
mod_dm <- fit_dm(Y = Y, X = X, n_iter = 100000L, n_thin = 10L, n_burnin = 5000L)
saveRDS(object = mod_dm, file = "./results_microbiome/dm.rds")
```

## Posterior-predictive distributions

Here, the posterior-predictive distributions under each model is
computed and the draws are saved as
`./results_microbiome/ppd_{model_name}.rds`.

``` r
y_ppc_zanim <- mod_zanim$GetPosteriorPredictive(in_sample = TRUE)
saveRDS(object = y_ppc_zanim, file = "./results_microbiome/ppd_zanim.rds")
y_ppc_zanim_ln_mgp <- mod_zanim_ln_mgp$GetPosteriorPredictive(in_sample = TRUE)
saveRDS(object = y_ppc_zanim_ln_mgp, file = "./results_microbiome/ppd_zanim_ln_mgp.rds")
y_ppc_zidm <- posterior_predictive_zidm(n_trials = n_trials,
                                        draws_alphas = mod_zidm$alphas,
                                        draws_zetas = mod_zidm$zetas)
saveRDS(object = y_ppc_zidm, file = "./results_microbiome/ppd_zidm.rds")
y_ppc_dm <- posterior_predictive_dm(n_trials = n_trials, draws_alphas = mod_zidm$alphas)
saveRDS(object = y_ppc_dm, file = "./results_microbiome/ppd_dm.rds")
```

## Log-likelihood

Here, the log-likelihood under each model across the posterior draws is
computed and the results are saved as
`./results_microbiome/log_like_{model_name}.rds`.

``` r
ll_zanim <- mod_zanim$LogPredictiveLikelihood(in_sample = TRUE, Y = Y,
                                              parallel = FALSE)
saveRDS(object = ll_zanim, file = "./results_microbiome/log_like_zanim.rds")
ll_zanim_ln_mgp <- mod_zanim_ln_mgp$LogPredictiveLikelihood(in_sample = TRUE, Y = Y,
                                                            parallel = TRUE)
saveRDS(object = ll_zanim_ln_mgp, file = "./results/log_like_zanim_ln_mgp.rds")
ll_zidm <- lpd_zidm(Y = Y, draws_alphas = mod_zidm$alphas, draws_zetas = mod_zidm$zetas)
saveRDS(object = ll_zidm, file = "./results_microbiome/log_like_zidm.rds")
ll_dm <- lpd_dm(Y = Y, draws_alphas = mod_dm$alphas)
saveRDS(object = ll_dm, file = "./results_microbiome/log_like_dm.rds")
```

# Model comparisons

This section provides codes to obtain the model comparison based on the
posterior-predictive and the widely applicable information criterion
(WAIC).

## Goodness-of-fit

First, the goodness-of-fit is based on the marginal ECDF of the observed
relative abundances of each taxa, $y_{ij}/N_i$, and the corresponding
posterior-predictive distributions obtained under the models.

The code chunk below load the posterior-predictive distributions under
each model, and generate Figure 4 of the paper.

``` r
y_ppc_zanim <- readRDS(file.path(path_results, "ppd_zanim.rds"))
y_ppc_zanim_ln <- readRDS(file.path(path_results, "ppd_zanim_ln_mgp.rds"))
y_ppc_zidm <- readRDS(file.path(path_results, "ppd_zidm.rds"))
y_ppc_dm <- readRDS(file.path(path_results, "ppd_dm.rds"))

Y_rel <- sweep(Y, MARGIN = 1, STATS = rowSums(Y), FUN = "/")
y_ppc_zanim <- sweep(y_ppc_zanim, MARGIN = c(1, 2),
                     STATS = apply(y_ppc_zanim, c(1, 2), sum), FUN = "/")
y_ppc_zanim_ln <- sweep(y_ppc_zanim_ln, MARGIN = c(1, 2),
                        STATS = apply(y_ppc_zanim_ln, c(1, 2), sum), FUN = "/")
y_ppc_zidm <- sweep(y_ppc_zidm, MARGIN = c(1, 2),
                    STATS = apply(y_ppc_zidm, c(1, 2), sum), FUN = "/")
y_ppc_dm <- sweep(y_ppc_dm, MARGIN = c(1, 2),
                  STATS = apply(y_ppc_dm, c(1, 2), sum), FUN = "/")

#
chosen_taxa <- c("Bacteroides", "Prevotella")

n_draws <- 3e3
list_plots <- list()
for (i in seq_along(chosen_taxa)) {
  j <- which(chosen_taxa[i] == taxa_names)
  data_y <- data.frame(value = rep(Y_rel[, j], times = 4L),
                       model = rep(c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg", "DM-reg"),
                                   each = n_sample))

  data_y_rep <- data.frame(value = c(t(y_ppc_zanim_ln[1:n_draws,,j]),
                                     t(y_ppc_zanim[1:n_draws,,j]),
                                     t(y_ppc_zidm[1:n_draws,,j]),
                                     t(y_ppc_dm[1:n_draws,,j])),
                           rep_id = rep(rep(seq_len(n_draws), each = n_sample), 4L),
                           model = rep(c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg", "DM-reg"),
                                       each = n_sample * n_draws))
  data_y_rep$model <- forcats::fct_relevel(data_y_rep$model, c("ZANIM-BART",
                                                               "ZANIM-LN-BART",
                                                               "ZIDM-reg", "DM-reg"))
  data_y$model <- forcats::fct_relevel(data_y$model, c("ZANIM-BART",
                                                       "ZANIM-LN-BART",
                                                       "ZIDM-reg", "DM-reg"))
  list_plots[[i]] <- ggplot(data = data_y) +
    facet_wrap(~model, nrow = 1) +
    stat_ecdf(data = data_y_rep,
              mapping = aes(x = value, group = rep_id),
              geom = "step", linewidth = 1.0, alpha = 0.3, pad = TRUE,
              col = "grey80") +
    stat_ecdf(data = data_y,
              mapping = aes(x = value, color = "y"), geom = "step",
              linewidth = 0.5, pad = TRUE, col = "black") +
    geom_rug(data = data_y, mapping = aes(x = value, color = "y"), col = "black") +
    scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    scale_x_continuous(breaks = scales::pretty_breaks(6)) +
    labs(x = expression(y[ij] / N[i]), y = "ECDF") +
    ggtitle(taxa_names[j])
}
cowplot::plot_grid(plotlist = list_plots, nrow = 2)
```

![](./figures_microbiome/load-ppc-1.png)<!-- -->

For each taxa, we compute the rank probability score (RPS) under the
four models and generate the Table S.3 from the paper.

``` r
rps_means <- matrix(nrow = 4, ncol = d)
for (j in seq_len(d)) {
  # Compute the (C)RPS
  rps_means[, j] <- c(
    mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc_zanim[,,j]))),
    mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc_zanim_ln[,,j]))),
    mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc_zidm[,,j]))),
    mean(scoringRules::crps_sample(y = Y_rel[, j], dat = t(y_ppc_dm[,,j])))
  )
}
rownames(rps_means) <- c("zanim", "zanim_ln", "zidm", "dm")
colnames(rps_means) <- taxa_names
rps_means <- rps_means[, sort(taxa_names)]
rowMeans(rps_means)
#>       zanim    zanim_ln        zidm          dm 
#> 0.004141191 0.003795096 0.009876177 0.014746261
xtable::xtable(t(rps_means*100)[, -c(5, 6)], digits = 3)
#> % latex table generated in R 4.4.3 by xtable 1.8-4 package
#> % Fri Jan 23 16:30:22 2026
#> \begin{table}[ht]
#> \centering
#> \begin{tabular}{rrrrr}
#>   \hline
#>  & zanim & zanim\_ln & zidm & dm \\ 
#>   \hline
#> Actinomycineae & 0.008 & 0.006 & 0.039 & 0.046 \\ 
#>   Alistipes & 0.963 & 0.631 & 2.570 & 2.884 \\ 
#>   Anaerotruncus & 0.015 & 0.014 & 0.076 & 0.074 \\ 
#>   Anaerovorax & 0.026 & 0.017 & 0.120 & 0.111 \\ 
#>   Bacteroides & 2.731 & 2.579 & 8.660 & 13.278 \\ 
#>   Bryantella & 0.010 & 0.010 & 0.021 & 0.042 \\ 
#>   Clostridiaceae 1 & 0.030 & 0.021 & 0.086 & 0.116 \\ 
#>   Coprobacillus & 0.058 & 0.042 & 0.066 & 0.097 \\ 
#>   Coprococcus & 0.023 & 0.020 & 0.062 & 0.064 \\ 
#>   Coriobacterineae & 0.028 & 0.021 & 0.084 & 0.088 \\ 
#>   Dialister & 0.431 & 0.300 & 0.723 & 0.823 \\ 
#>   Dorea & 0.103 & 0.088 & 0.405 & 0.376 \\ 
#>   Erysipelotrichaceae & 0.123 & 0.088 & 0.404 & 0.411 \\ 
#>   Faecalibacterium & 0.656 & 0.595 & 1.751 & 1.933 \\ 
#>   Holdemania & 0.019 & 0.014 & 0.077 & 0.077 \\ 
#>   Lachnospira & 0.051 & 0.052 & 0.101 & 0.112 \\ 
#>   Lachnospiraceae & 0.975 & 0.837 & 2.625 & 3.220 \\ 
#>   Parabacteroides & 0.509 & 0.487 & 2.225 & 2.527 \\ 
#>   Peptostreptococcaceae & 0.144 & 0.080 & 0.456 & 0.443 \\ 
#>   Prevotella & 3.217 & 3.281 & 2.701 & 9.620 \\ 
#>   Roseburia & 0.267 & 0.244 & 1.207 & 1.323 \\ 
#>   Ruminococcaceae & 0.077 & 0.086 & 0.692 & 0.707 \\ 
#>   Ruminococcus & 0.370 & 0.287 & 0.649 & 0.724 \\ 
#>   Streptococcus & 0.019 & 0.016 & 0.107 & 0.100 \\ 
#>   Subdoligranulum & 0.316 & 0.303 & 1.239 & 1.310 \\ 
#>   Sutterella & 0.398 & 0.479 & 0.411 & 0.669 \\ 
#>   Turicibacter & 0.012 & 0.012 & 0.039 & 0.054 \\ 
#>   Veillonella & 0.016 & 0.016 & 0.058 & 0.061 \\ 
#>    \hline
#> \end{tabular}
#> \end{table}
```

## WAIC

To compute the WAIC,e first load the log-likelihood of each model and
use the function `{loo::waic}`. The to obtain Table 2 is provided below

``` r
ll_zanim <- readRDS(file.path(path_results, "log_like_zanim.rds"))
ll_zanim_ln_mgp <- readRDS(file.path(path_results, "log_like_zanim_ln_mgp.rds"))
ll_zidm <- readRDS(file.path(path_results, "log_like_zidm.rds"))
ll_dm <- readRDS(file.path(path_results, "log_like_dm.rds"))
list_waics <- list(zanim_200 = loo::waic(ll_zanim),
                   zanim_ln_mgp = loo::waic(ll_zanim_ln_mgp),
                   zidm = loo::waic(ll_zidm),
                   dm = loo::waic(ll_dm))
tab_waic <- as.data.frame(loo::loo_compare(list_waics))
tab_waic$lpd <- tab_waic$elpd_waic + tab_waic$p_waic
tab_waic$model <- c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg", "DM-reg")
tab_waic <- tab_waic[, c("model", "lpd", "p_waic", "waic")]
print(xtable::xtable(tab_waic, digits = c(0, 0, 2, 2, 2)), include.rownames = FALSE)
#> % latex table generated in R 4.4.3 by xtable 1.8-4 package
#> % Fri Jan 23 16:30:22 2026
#> \begin{table}[ht]
#> \centering
#> \begin{tabular}{lrrr}
#>   \hline
#> model & lpd & p\_waic & waic \\ 
#>   \hline
#> ZANIM-LN-BART & -5836.17 & 1028.59 & 13729.52 \\ 
#>   ZANIM-BART & -5902.73 & 1086.05 & 13977.57 \\ 
#>   ZIDM-reg & -9090.82 & 1499.43 & 21180.49 \\ 
#>   DM-reg & -11211.43 & 2740.23 & 27903.32 \\ 
#>    \hline
#> \end{tabular}
#> \end{table}
```

# Variable selection

To obtain the results of variable selection given in Figure 5, the model
objects should be loaded to access the marginal posterior probability of
inclusion (MPPI).

``` r
mod_zanim <- readRDS(file = file.path(path_results, "zanim_bart.rds"))
mod_zanim_ln <- readRDS(file = file.path(path_results, "zanim_ln_bart_mgp.rds"))
mod_zidm <- readRDS(file = file.path(path_results, "zidm.rds"))
mod_dm <- readRDS(file = file.path(path_results, "dm.rds"))
```

``` r
data_mppi_count <- data.frame(
  mppi = c(
    apply(mod_zanim_ln$varcount_theta > 0, c(1, 2), mean),
           apply(mod_zanim$varcount_theta > 0, c(1, 2), mean),
           mod_zidm$mppi_count, mod_dm$mppi_count),
  index = rep(seq_len(length.out = p*d), times = 4L),
  category_index = rep(rep(1:d, each = p), times = 4L),
  model = rep(c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg", "DM-reg"), each = p*d))

# Sorting and create a index of sorted
data_mppi_count <- data_mppi_count[order(data_mppi_count$model, -data_mppi_count$mppi), ]
data_mppi_count$index2 <- ave(data_mppi_count$mppi, data_mppi_count$model, FUN = seq_along)
data_mppi_count$model <- forcats::fct_relevel(data_mppi_count$model,
                                              c("ZANIM-BART", "ZANIM-LN-BART",
                                                "ZIDM-reg", "DM-reg"))

data_mppi_zi <- data.frame(
  mppi = c(apply(mod_zanim_ln$varcount_zeta > 0, c(1, 2), mean), 
           apply(mod_zanim$varcount_zeta > 0, c(1, 2), mean), mod_zidm$mppi_zi),
  index = rep(seq_len(length.out = p*d), times = 3L),
  model = rep(c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg"), each = p*d))
# Sorting and create a index of sorted
data_mppi_zi <- data_mppi_zi[order(data_mppi_zi$model, -data_mppi_zi$mppi), ]
data_mppi_zi$index2 <- ave(data_mppi_zi$mppi, data_mppi_zi$model, FUN = seq_along)
data_mppi_zi$model <- forcats::fct_relevel(data_mppi_zi$model, c("ZANIM-BART",
                                                                 "ZANIM-LN-BART",
                                                                 "ZIDM-reg"))

# Plotting:

p_mppi_count <- ggplot(data_mppi_count, aes(x = index2, y = mppi)) +
  facet_wrap(~model, nrow = 1) +
  geom_point(show.legend = FALSE) +
  geom_abline(slope = 0, intercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  labs(x = "Taxa/Covariate Index", y = "MPPI")


p_mppi_zi <- ggplot(data_mppi_zi, aes(x = index2, y = mppi)) +
  facet_wrap(~model) +
  geom_point() +
  geom_abline(slope = 0, intercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  labs(x = "Taxa/Covariate Index", y = "MPPI")
cowplot::plot_grid(p_mppi_count, p_mppi_zi, ncol = 1, labels = "AUTO")
```

![](./figures_microbiome/mppi-1.png)<!-- -->

# Inspect convergence of algorithms

# Posterior projection effects under ZANIM-LN-BART model
