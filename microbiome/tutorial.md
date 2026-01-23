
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
path_results <- "./results"
list.files(path = path_results)
#>  [1] "dm.rds"                    "log_like_dm.rds"          
#>  [3] "log_like_zanim_ln_mgp.rds" "log_like_zanim.rds"       
#>  [5] "log_like_zidm.rds"         "ppd_dm_.rds"              
#>  [7] "ppd_dm.rds"                "ppd_zanim_ln_mgp.rds"     
#>  [9] "ppd_zanim.rds"             "ppd_zidm.rds"             
#> [11] "zanim_bart.rds"            "zanim_ln_bart_mgp.rds"    
#> [13] "zidm.rds"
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
results are provided in the folder `results`.

``` r
if (!file.exists(file.path(path_results, "zanim_bart.rds"))) {
  # Run MCMC of ZANIM-BART model
  mod_zanim <- ZANIMBART$new(Y = Y, X_theta = X, X_zeta = X)
  mod_zanim$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                      ndpost = NDPOST, nskip = NSKIP, update_sigma_theta = TRUE,
                      keep_draws = TRUE, sparse = rep(TRUE, 2),
                      alpha_random = rep(FALSE, 2))
  mod_zanim$RunMCMC()
  saveRDS(object = mod_zanim, file = file.path(path_results, "zanim_bart.rds"))
} else {
  # Load model object
  mod_zanim <- readRDS(file = file.path(path_results, "zanim_bart.rds"))
}

if (!file.exists(file.path(path_results, "zanim_ln_bart_mgp.rds"))) {
  # Run MCMC of ZANIM-LN-BART model
  mod_zanim_ln <- ZANIMLogNormalBART$new(Y = Y, X_theta = X, X_zeta = X)
  mod_zanim_ln$SetupMCMC(ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                         ndpost = NDPOST, nskip = NSKIP,
                         keep_draws = TRUE, update_sigma_theta = TRUE,
                         sparse = rep(TRUE, 2L),
                         shape_lsphis = 3, a1_gs = 2.1, a2_gs = 3.1,
                         alpha_random = rep(FALSE, 2L), q_factors = Q_FACTORS,
                         alpha_sparse = c(1.0, 1.0), covariance_type = 3L)
  mod_zanim_ln$RunMCMC()
  saveRDS(object = mod_zanim_ln,
          file = file.path(path_results, "zanim_ln_bart_mgp.rds"))
} else {
  # Load model object
  mod_zanim_ln <- readRDS(file = file.path(path_results, "zanim_ln_bart_mgp.rds"))
}

if (!file.exists(file.path(path_results, "zidm.rds"))) {
  # Run MCMC of ZIDM-reg model
  mod_zidm <- fit_zidm(Y, X, X, n_iter = 100000L, n_thin = 10L, n_burnin = 5000L)
  saveRDS(object = mod_zidm, file = file.path(path_results, "zidm.rds"))
} else {
  # Load model object
  mod_zidm <- readRDS(file = file.path(path_results, "zidm.rds"))
}

if (!file.exists(file.path(path_results, "dm.rds"))) {
  # Run MCMC of DM-reg model
  mod_dm <- fit_dm(Y = Y, X = X, n_iter = 100000L, n_thin = 10L, n_burnin = 5000L)
  saveRDS(object = mod_dm, file = file.path(path_results, "dm.rds"))
} else {
  # Load model object
  mod_dm <- readRDS(file = file.path(path_results, "dm.rds"))
}
```

## Posterior-predictive distributions

Here, the posterior-predictive distributions under each model is
computed and the draws are saved as `./results/ppd_{model_name}.rds`.

``` r
# ZANIM-BART
if (!file.exists(file.path(path_results, "ppd_zanim.rds"))) {
  y_ppc_zanim <- mod_zanim$GetPosteriorPredictive(in_sample = TRUE)
  saveRDS(object = y_ppc_zanim, file = file.path(path_results, "ppd_zanim.rds"))
} else {
  y_ppc_zanim <- readRDS(file.path(path_results, "ppd_zanim.rds"))
}
# ZANIM-LN-BART
if (!file.exists(file.path(path_results, "ppd_zanim_ln_mgp.rds"))) {
  y_ppc_zanim_ln <- mod_zanim_ln$GetPosteriorPredictive(in_sample = TRUE)
  saveRDS(object = y_ppc_zanim_ln, file = file.path(path_results, "ppd_zanim_ln_mgp.rds"))
} else {
  y_ppc_zanim_ln <- readRDS(file.path(path_results, "ppd_zanim_ln_mgp.rds"))
}

# ZIDM-reg
if (!file.exists(file.path(path_results, "ppd_zidm.rds"))) {
  y_ppc_zidm <- posterior_predictive_zidm(n_trials = n_trials,
                                          draws_alphas = mod_zidm$alphas,
                                          draws_zetas = mod_zidm$zetas)
  saveRDS(object = y_ppc_zidm, file = file.path(path_results, "ppd_zidm.rds"))
} else {
  y_ppc_zidm <- readRDS(file.path(path_results, "ppd_zidm.rds"))
}

# DM-reg
if (!file.exists(file.path(path_results, "ppd_dm.rds"))) {
  y_ppc_dm <- posterior_predictive_dm(n_trials = n_trials, draws_alphas = mod_dm$alphas)
  saveRDS(object = y_ppc_dm, file = "./results/ppd_dm.rds")
} else {
  y_ppc_dm <- readRDS(file.path(path_results, "ppd_dm_.rds"))
}
```

## Log-likelihood

Here, the log-likelihood under each model across the posterior draws is
computed and the results are saved as
`./results/log_like_{model_name}.rds`.

``` r
if (!file.exists(file.path(path_results, "log_like_zanim.rds"))) {
  ll_zanim <- mod_zanim$LogPredictiveLikelihood(in_sample = TRUE, Y = Y,
                                                parallel = FALSE)
  saveRDS(object = ll_zanim, file = file.path(path_results, "log_like_zanim.rds"))
} else {
  ll_zanim <- readRDS(file.path(path_results, "log_like_zanim.rds"))
}

if (!file.exists(file.path(path_results, "log_like_zanim_ln_mgp.rds"))) {
  ll_zanim_ln_mgp <- mod_zanim_ln$LogPredictiveLikelihood(in_sample = TRUE, Y = Y,
                                                          parallel = FALSE)
  saveRDS(object = ll_zanim_ln_mgp, file = file.path(path_results, "log_like_zanim_ln_mgp.rds"))
} else {
  ll_zanim_ln_mgp <- readRDS(file.path(path_results, "log_like_zanim_ln_mgp.rds"))
}

if (!file.exists(file.path(path_results, "log_like_zidm.rds"))) {
  ll_zidm <- lpd_zidm(Y = Y, draws_alphas = mod_zidm$alphas,
                      draws_zetas = mod_zidm$zetas)
  saveRDS(object = ll_zidm, file = file.path(path_results, "log_like_zidm.rds"))
} else {
  ll_zidm <- readRDS(file.path(path_results, "log_like_zidm.rds"))
}

if (!file.exists(file.path(path_results, "log_like_dm.rds"))) {
  ll_dm <- lpd_dm(Y = Y, draws_alphas = mod_dm$alphas)
  saveRDS(object = ll_dm, file = file.path(path_results, "log_like_dm.rds"))
} else {
  ll_dm <- readRDS(file.path(path_results, "log_like_dm.rds"))
}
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
Y_rel <- sweep(Y, MARGIN = 1, STATS = rowSums(Y), FUN = "/")
y_ppc_zanim <- sweep(y_ppc_zanim, MARGIN = c(1, 2),
                     STATS = apply(y_ppc_zanim, c(1, 2), sum), FUN = "/")
y_ppc_zanim_ln <- sweep(y_ppc_zanim_ln, MARGIN = c(1, 2),
                        STATS = apply(y_ppc_zanim_ln, c(1, 2), sum), FUN = "/")
y_ppc_zidm <- sweep(y_ppc_zidm, MARGIN = c(1, 2),
                    STATS = apply(y_ppc_zidm, c(1, 2), sum), FUN = "/")
y_ppc_dm <- sweep(y_ppc_dm, MARGIN = c(1, 2),
                  STATS = apply(y_ppc_dm, c(1, 2), sum), FUN = "/")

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

![](./figures/load-ppc-1.png)<!-- -->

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
#> 0.004141191 0.003795096 0.009876177 0.027017781
xtable::xtable(t(rps_means*100)[, -c(5, 6)], digits = 3)
#> % latex table generated in R 4.4.3 by xtable 1.8-4 package
#> % Fri Jan 23 21:51:12 2026
#> \begin{table}[ht]
#> \centering
#> \begin{tabular}{rrrrr}
#>   \hline
#>  & zanim & zanim\_ln & zidm & dm \\ 
#>   \hline
#> Actinomycineae & 0.008 & 0.006 & 0.039 & 0.089 \\ 
#>   Alistipes & 0.963 & 0.631 & 2.570 & 5.207 \\ 
#>   Anaerotruncus & 0.015 & 0.014 & 0.076 & 0.166 \\ 
#>   Anaerovorax & 0.026 & 0.017 & 0.120 & 0.234 \\ 
#>   Bacteroides & 2.731 & 2.579 & 8.660 & 37.672 \\ 
#>   Bryantella & 0.010 & 0.010 & 0.021 & 0.061 \\ 
#>   Clostridiaceae 1 & 0.030 & 0.021 & 0.086 & 0.169 \\ 
#>   Coprobacillus & 0.058 & 0.042 & 0.066 & 0.107 \\ 
#>   Coprococcus & 0.023 & 0.020 & 0.062 & 0.128 \\ 
#>   Coriobacterineae & 0.028 & 0.021 & 0.084 & 0.162 \\ 
#>   Dialister & 0.431 & 0.300 & 0.723 & 1.040 \\ 
#>   Dorea & 0.103 & 0.088 & 0.405 & 0.665 \\ 
#>   Erysipelotrichaceae & 0.123 & 0.088 & 0.404 & 0.629 \\ 
#>   Faecalibacterium & 0.656 & 0.595 & 1.751 & 3.488 \\ 
#>   Holdemania & 0.019 & 0.014 & 0.077 & 0.168 \\ 
#>   Lachnospira & 0.051 & 0.052 & 0.101 & 0.223 \\ 
#>   Lachnospiraceae & 0.975 & 0.837 & 2.625 & 6.935 \\ 
#>   Parabacteroides & 0.509 & 0.487 & 2.225 & 4.180 \\ 
#>   Peptostreptococcaceae & 0.144 & 0.080 & 0.456 & 0.579 \\ 
#>   Prevotella & 3.217 & 3.281 & 2.701 & 6.646 \\ 
#>   Roseburia & 0.267 & 0.244 & 1.207 & 2.118 \\ 
#>   Ruminococcaceae & 0.077 & 0.086 & 0.692 & 0.935 \\ 
#>   Ruminococcus & 0.370 & 0.287 & 0.649 & 1.120 \\ 
#>   Streptococcus & 0.019 & 0.016 & 0.107 & 0.216 \\ 
#>   Subdoligranulum & 0.316 & 0.303 & 1.239 & 1.855 \\ 
#>   Sutterella & 0.398 & 0.479 & 0.411 & 0.633 \\ 
#>   Turicibacter & 0.012 & 0.012 & 0.039 & 0.091 \\ 
#>   Veillonella & 0.016 & 0.016 & 0.058 & 0.132 \\ 
#>    \hline
#> \end{tabular}
#> \end{table}
```

## WAIC

To compute the WAIC,e first load the log-likelihood of each model and
use the function `{loo::waic}`. The to obtain Table 2 is provided below

``` r
list_waics <- list(zanim = loo::waic(ll_zanim),
                   zanim_ln = loo::waic(ll_zanim_ln_mgp),
                   zidm = loo::waic(ll_zidm),
                   dm = loo::waic(ll_dm))
tab_waic <- as.data.frame(loo::loo_compare(list_waics))
tab_waic$lpd <- tab_waic$elpd_waic + tab_waic$p_waic
tab_waic$model <- c("ZANIM-LN-BART", "ZANIM-BART", "ZIDM-reg", "DM-reg")
tab_waic <- tab_waic[, c("model", "lpd", "p_waic", "waic")]
print(xtable::xtable(tab_waic, digits = c(0, 0, 2, 2, 2)), include.rownames = FALSE)
#> % latex table generated in R 4.4.3 by xtable 1.8-4 package
#> % Fri Jan 23 21:51:12 2026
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

Here, the variable selection results based on the mar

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

![](./figures/mppi-1.png)<!-- -->

# Inspect convergence of algorithms

In the supplementary material of the paper the convergence of the MCMC
algorithms is assessed through the traceplot of the FROB norms between
the observed compositional and the posterior draws of the
individual-level probabilities. The code below reproduce Figure S.4. of
the paper.

``` r
empirical_vartheta <- sweep(Y, MARGIN = 1, STATS = rowSums(Y), FUN = "/")
ndpost <- dim(mod_zidm$varthetas)[3L]
frob_zidm <- zanicc::compute_frob(true_values = empirical_vartheta,
                                  draws = mod_zidm$varthetas)
frob_dm <- zanicc::compute_frob(true_values = empirical_vartheta,
                                draws = mod_dm$varthetas)
frob_zanim <- zanicc::compute_frob(true_values = empirical_vartheta,
                                   draws = mod_zanim$draws_abundance[,,1:ndpost])
frob_zanim_ln_mgp <- zanicc::compute_frob(true_values = empirical_vartheta,
                                          draws = mod_zanim_ln$draws_abundance[,,1:ndpost])
ess_s <- cbind(zanim = coda::effectiveSize(coda::as.mcmc(frob_zanim)),
               zanim_ln_mgp = coda::effectiveSize(coda::as.mcmc(frob_zanim_ln_mgp)),
               zidm = coda::effectiveSize(coda::as.mcmc(frob_zidm)),
               dm = coda::effectiveSize(coda::as.mcmc(frob_dm)))
ess_s
#>         zanim zanim_ln_mgp     zidm       dm
#> var1 1051.559     2144.057 635.5094 460.5902
data_frobs <- data.frame(iter = rep(seq_len(ndpost), times = 4L),
                         frobs = c(frob_dm, frob_zidm, frob_zanim, frob_zanim_ln_mgp),
                         model = rep(c("DM-reg", "ZIDM-reg", "ZANIM-BART", 
                                       "ZANIM-LN-BART"), each = ndpost))
data_frobs$model <- forcats::fct_relevel(data_frobs$model, 
                                         c("ZANIM-BART", "ZANIM-LN-BART",
                                           "ZIDM-reg", "DM-reg"))
ggplot(data = data_frobs, aes(x = iter, y = frobs)) +
  facet_wrap(~model) +
  geom_line() +
  labs(x = "Iteration (t)", 
       y = latex2exp::TeX("$FROB\\left(\\vartheta^{(t)}\\right)$")) +
  scale_x_continuous(breaks = c(1, seq.int(1000, 5000, by = 1000))) +
  scale_y_continuous(breaks = scales::pretty_breaks(6))
```

![](./figures/frob-convergence-1.png)<!-- -->

# Posterior projection effects under ZANIM-LN-BART model

To obtain the Figures S.5 and S.6 using the posterior projection method
of Woody et al. (2021), first load the function `{gam_additive_summary}`
using:

``` r
source("./gam_additive_summary.R")
```

Note that this function requires `mgcv::gam` function. The code below
reproduce Figure S.5 of the paper.

``` r
clean_x <- function(x) {
  clean_x <- gsub("[[:space:]]+", "_", x)
  clean_x <- gsub("[[:punct:]]", "_", clean_x)
  clean_x <- gsub("_+", "_", clean_x)
  clean_x <- gsub("^_|_$", "", clean_x)
  clean_x
}
covariate_names <- clean_x(covariate_names)
colnames(X) <- covariate_names

# Compute the MPPI
mppi_zi_zanim_ln <- apply(mod_zanim_ln$varcount_zeta > 0, c(1, 2), mean)
mppi_count_zanim_ln <- apply(mod_zanim_ln$varcount_theta > 0, c(1, 2), mean)
rownames(mppi_count_zanim_ln) <- covariate_names
rownames(mppi_zi_zanim_ln) <- covariate_names

# Prevotella index
j <- 16

# Compositional probability \theta_{ij}
all_covariates <- names(tail(sort(mppi_count_zanim_ln[, j]), 25))
main_covariates <- covariate_names[mppi_count_zanim_ln[, j] > 0.98]

# Posterior draws transformed at the real line
f_theta <- stats::qlogis(mod_zanim_ln$draws_theta[,j,])

# Fit using all important covariates
fit_gam_count_all <- gam_additive_summary(X = X[, all_covariates, drop = FALSE],
                                          f_samples = f_theta,
                                          select = FALSE)
# Fit without one of the chosen_covariates
chosen_covariates <- c("Sodium", "Retinol", "Potassium")

list_summarry2_count <- list()
for (i in seq_along(chosen_covariates)) {
  wo <- all_covariates[-which(all_covariates == chosen_covariates[i])]
  fit_gam_count_wo <- gam_additive_summary(X = X[, wo, drop = FALSE],
                                           f_samples = f_theta,
                                           select = FALSE, get_partial_effects = FALSE)
  list_summarry2_count[[i]] <- data.frame(x = fit_gam_count_wo$summaryRsq,
                                          wo = chosen_covariates[i])
}
# Tidy the data
data_s2_count <- do.call(rbind, list_summarry2_count)
data_s2_count <- rbind(data_s2_count, data.frame(x = fit_gam_count_all$summaryRsq,
                                                 wo = "All"))
data_s2_count$label <- dplyr::case_when(data_s2_count$wo == "Sodium" ~ "w/o Sodium",
                                        data_s2_count$wo == "Retinol" ~ "w/o Retinol",
                                        data_s2_count$wo == "Potassium" ~ "w/o Potassium",
                                        data_s2_count$wo == "All" ~ "All")
data_s2_count$label <- forcats::fct_relevel(data_s2_count$label,
                                            "All",
                                            "w/o Sodium",
                                            "w/o Retinol", "w/o Potassium")
# Plot the summary R2
p_s2_count <- ggplot(data_s2_count, aes(x = x, fill = label, col = label)) +
  geom_density(alpha = 0.5) +
  colorspace::scale_fill_discrete_qualitative() +
  labs(fill = "", col = "", x = latex2exp::TeX("summary $\\R^2$"))

# Plot the posterior projection effect
pe_count <- subset(fit_gam_count_all$partial_effects,
                   subset = fit_gam_count_all$partial_effects$term %in% chosen_covariates) |>
  ggplot() +
  facet_wrap(~term, scales = "free", ncol = 1) +
  geom_ribbon(aes(x, ymin = f_lo80, ymax = f_hi80),
              fill = "grey80", alpha = 0.5) +
  geom_ribbon(aes(x, ymin = f_lo50, ymax = f_hi50),
              fill = "grey60", alpha = 0.5) +
  geom_line(aes(x, f_mean), col = "black") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_rug(aes(x, f_mean), sides = "b", alpha = 0.25) +
  labs(x = expression(x[i]), y = "Partial effect")

cowplot::plot_grid(pe_count, p_s2_count, labels = "AUTO", align = "h",
                   axis = "tb")
```

![](./figures/posterior-projection-count-1.png)<!-- -->

Finally, the code below reproduce Figure S.6.

``` r
# Check all and the main covariates
all_covariates_zi <- names(tail(sort(mppi_zi_zanim_ln[, j]), 20))
main_covariates_zi <- covariate_names[mppi_zi_zanim_ln[, j] > 0.5]

# Posterior draws of \zeta_{ij} transformed
f_zeta <- stats::qnorm(mod_zanim_ln$draws_zeta[,j,])

# Fit using all covariates
fit_gam_zi <- gam_additive_summary(X = X[, all_covariates_zi, drop = FALSE],
                                   f_samples = f_zeta, select = FALSE)

list_s2_zi <- list()
for (i in seq_along(main_covariates_zi)) {
  wo <- all_covariates_zi[-which(all_covariates_zi == main_covariates_zi[i])]
  fit_wo <- gam_additive_summary(X = X[, wo, drop = FALSE],
                                 f_samples = f_zeta, select = FALSE,
                                 get_partial_effects = FALSE)
  list_s2_zi[[i]] <- data.frame(x = fit_wo$summaryRsq,
                                wo = main_covariates_zi[i])
}
data_s2_zi <- do.call(rbind, list_s2_zi)
data_s2_zi <- rbind(data_s2_zi, data.frame(x = fit_gam_zi$summaryRsq, wo = "All"))
data_s2_zi$label <- dplyr::case_when(data_s2_zi$wo == "Choline_Sphingomyelin" ~ "w/o Choline Sphingomyelin",
                                     data_s2_zi$wo == "Glycemic_Index" ~ "w/o Glycemic Index",
                                     data_s2_zi$wo == "All" ~ "All")
data_s2_zi$label <- forcats::fct_relevel(data_s2_zi$label,
                                         "All", "w/o Choline Sphingomyelin",
                                         "w/o Glycemic Index")

# Plot the summary R2
p_s2_zi <- dplyr::filter(data_s2_zi, label != "w/o Glycemic Index") |>
  ggplot(aes(x = x, fill = label, col = label)) +
  geom_density(alpha = 0.5) +
  colorspace::scale_fill_discrete_qualitative() +
  labs(fill = "", col = "", x = latex2exp::TeX("summary $\\R^2$"))

# Plot the effects of the main covariates (MPPI > 0.98)
pe_zi <- fit_gam_zi$partial_effects |>
  dplyr::filter(term == "Choline_Sphingomyelin") |>
  ggplot() +
  geom_ribbon(aes(x, ymin = f_lo80, ymax = f_hi80),
              fill = "grey80", alpha = 0.5) +
  geom_ribbon(aes(x, ymin = f_lo50, ymax = f_hi50),
              fill = "grey60", alpha = 0.5) +
  geom_line(aes(x, f_mean), col = "black") +
  geom_rug(aes(x, f_mean), sides = "b", alpha = 0.25) +
  labs(x = "Choline Sphingomyelin", y = "Partial effect") +
  geom_hline(yintercept = 0, linetype = "dashed")
```

``` r
cowplot::plot_grid(pe_zi, p_s2_zi, labels = "AUTO", align = "h", axis = "tb")
```

![](./figures/unnamed-chunk-2-1.png)<!-- -->
