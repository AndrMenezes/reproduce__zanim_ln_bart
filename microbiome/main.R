rm(list = ls());gc()

source("./utils/gam_additive_summary.R")
source("./utils/wrapper_models.R")
source("./utils/ppc.R")
library(zanicc)
library(parallel)
library(ggplot2)
library(cowplot)
library(xtable)
# library(ZIDM)
# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)


# Subset of taxa
chosen_taxa <- c("Bacteroides", "Prevotella", "Ruminococcus", "Parasutterella",
                 "Oscillibacter", "Subdoligranulum", "Faecalibacterium",
                 "Parabacteroides", "Alistipes", "Odoribacter", "Barnesiella",
                 "Phascolarctobacterium", "Coprococcus")

# MCMC settings ---------------------------------------------------------------
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L

# Paths
path_local <- "./microbiome"
d_id <- paste0("d", length(chosen_taxa))
cov_id <- "ffq"
path_reg_models <- file.path(path_local, "results")
path_results <- file.path(path_local, "results", d_id, cov_id)
if (!file.exists(path_results)) dir.create(path_results, recursive = TRUE)

# Import data ------------------------------------------------------------------
tmp <- readRDS(file = file.path(path_local, "data", "microbiome_gut.rds"))
Y <- tmp$Y[, chosen_taxa]
X <- if (cov_id == "ffq") tmp$X_ffq else tmp$X_recall
Y_rel <- sweep(Y, MARGIN = 1, STATS = rowSums(Y), FUN = "/")
n_trials <- rowSums(Y)
taxa_names <- colnames(Y)
covariate_names <- colnames(X)
d <- ncol(Y)
n_sample <- nrow(Y)
p <- ncol(X)
dim(X)
dim(Y)

tab_stats <- cbind(mean = colMeans(Y), di = apply(Y, 2, var) / colMeans(Y),
                   prop0 = colMeans(Y == 0),
                   zi = apply(Y, 2, zi_binomial, N = rowSums(Y)))
tab_stats
mdi(Y)
mcv(Y)
zi_multinomial(Y)
mean(Y == 0)

# Fitting models ---------------------------------------------------------------

# Multinomial logistic BART
f_mult_bart <- file.path(path_results, "mult_bart.rds")
if (file.exists(f_mult_bart)) {
  ml_bart <- readRDS(f_mult_bart)
} else {
  ml_bart <- zanicc(Y = Y, X_count = X, model = "mult_bart",
                    ntrees_theta = NTREES_THETA, ndpost = NDPOST,
                    nskip = NSKIP, keep_draws = TRUE, sparse = TRUE)
  saveRDS(object = ml_bart, file = f_mult_bart)
}
colMeans(ml_bart$avg_leaves)
ml_bart$accept_rate

# Multinomial logistic BART
f_mult_ln_bart <- file.path(path_results, "mult_ln_bart.rds")
if (file.exists(f_mult_ln_bart)) {
  mln_bart <- readRDS(f_mult_ln_bart)
} else {
  mln_bart <- zanicc(Y = Y, X_count = X, model = "mult_ln_bart",
                     ntrees_theta = NTREES_THETA, ndpost = NDPOST,
                     nskip = NSKIP, keep_draws = TRUE, sparse = TRUE,
                     covariance_type = "fa_mgp")
  saveRDS(object = mln_bart, file = f_mult_ln_bart)
}

# ZANIM-BART
f_zanim_bart <- file.path(path_results, "zanim_bart.rds")
if (file.exists(f_zanim_bart)) {
  zanim_bart <- readRDS(f_zanim_bart)
} else {
  zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                       sparse = rep(TRUE, 2))
  saveRDS(object = zanim_bart, file = f_zanim_bart)
}
colMeans(zanim_bart$avg_leaves_theta)
colMeans(zanim_bart$avg_leaves_zeta)

# ZANIM-LN-BART
f_zanim_ln_bart <- file.path(path_results, "zanim_ln_bart.rds")
if (file.exists(f_zanim_ln_bart)) {
  zanim_ln_bart <- readRDS(f_zanim_ln_bart)
} else {
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          sparse = rep(TRUE, 2), covariance_type = "fa_mgp")
  saveRDS(object = zanim_ln_bart, file = f_zanim_ln_bart)
}
colMeans(zanim_ln_bart$avg_leaves_theta)
colMeans(zanim_ln_bart$avg_leaves_zeta)


f_zidm_bvs <- file.path(path_results, "zidm_bvs.rds")
if (file.exists(f_zidm_bvs)) {
  zidm_bvs <- readRDS(f_zidm_bvs)
} else {
  zidm_bvs <- fit_zidm(Y = Y, X_theta = X, X_zeta = X, n_iter = 10000, n_thin = 1L,
                       n_burnin = 5000L, seed = 2)
  saveRDS(object = zidm_bvs, file = f_zidm_bvs)
}

f_dm_bvs <- file.path(path_results, "dm_bvs.rds")
if (file.exists(f_dm_bvs)) {
  dm_bvs <- readRDS(f_dm_bvs)
} else {
  dm_bvs <- fit_dm(Y = Y, X = X, n_iter = 10000, n_thin = 1L, n_burnin = 5000L)
  saveRDS(object = dm_bvs, file = f_dm_bvs)
}

times <- cbind(zanim_bart = zanim_bart$elapsed_time[3],
               zanim_ln_bart = zanim_ln_bart$elapsed_time[3],
               ml_bart = ml_bart$elapsed_time[3],
               mln_bart = mln_bart$elapsed_time[3],
               zidm_bvs = zidm_bvs$elapsed_time[3], dm_bvs = dm_bvs$elapsed_time[3])

# Generate posterior-predictive distribution -----------------------------------
models_label <- c("ZANIM-BART", "ZANIM-LN-BART", "ML-BART", "MLN-BART",
                  "ZIDM-bvs", "DM-bvs")
f_yppc <- file.path(path_results, "list_yppc.rds")
if (file.exists(f_yppc)) {
  list_yppc <- readRDS(f_yppc)
} else {
  y_ml_bart <- ppd(ml_bart, relative = FALSE)
  y_mln_bart <- ppd(mln_bart, relative = FALSE)
  y_zanim_bart <- ppd(zanim_bart, relative = FALSE)
  y_zanim_ln_bart <- ppd(zanim_ln_bart, relative = FALSE)
  y_zidm <-  posterior_predictive_zidm(n_trials = n_trials,
                                       draws_alphas = zidm_bvs$alphas,
                                       draws_zetas = zidm_bvs$zetas,
                                       relative = FALSE)
  y_dm <- posterior_predictive_dm(n_trials = n_trials, draws_alphas = dm_bvs$alphas,
                                  relative = FALSE)
  list_yppc <- list(y_zanim_bart, y_zanim_ln_bart, y_ml_bart, y_mln_bart,
                    y_zidm, y_dm)
  names(list_yppc) <- models_label
  saveRDS(object = list_yppc, file = f_yppc)
}

# Multivariate DI --------------------------------------------------------------
res_mcv <- ppc_stat(Y_obs = Y, list_Y_ppc = list_yppc, stat_fun = mcv)
p_mcv_den <- ggplot(data = res_mcv$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = res_mcv$t_obs, col = "black", linetype = "dashed") +
  labs(x = "MCV", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_mcv_hist <- ggplot(data = res_mcv$df, aes(x = x)) +
  facet_wrap(~model) +
  geom_histogram(aes(y = after_stat(density)), bins = 40L, fill = "grey80",
                 col = "black") +
  geom_vline(xintercept = res_mcv$t_obs, col = "black", linetype = "dashed") +
  # geom_vline(xintercept = mcv(Y = Y_train), col = "red") +
  labs(x = "MCV", y = "Density")
p_mcv_bp <- ggplot(data = res_mcv$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_mcv$t_obs, col = "black") +
  labs(x = "", y = "MCV")

# Marginal DI -------------------------------------------------------------
res_mdi <- ppc_stat(Y_obs = Y, list_Y_ppc = list_yppc, stat_fun = mdi)
p_mdi_den <- ggplot(data = res_mdi$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = res_mdi$t_obs, col = "black", linetype = "dashed") +
  labs(x = "MDI", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_mdi_hist <- ggplot(data = res_mdi$df, aes(x = x, after_stat(density))) +
  facet_wrap(~model, nrow = 3) +
  geom_histogram(bins = 40L, fill = "grey80", col = "grey") +
  geom_vline(xintercept = res_mdi$t_obs, col = "black", linetype = "dashed") +
  # geom_vline(xintercept = mdi(Y = Y_train), col = "red") +
  labs(x = "MDI", y = "Density")
p_mdi_bp <- ggplot(data = res_mdi$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_mdi$t_obs, col = "black") +
  labs(x = "", y = "MDI")

# Avg total zero ---------------------------------------------------------------
avg_zero <- function(Y) mean(Y == 0)
res_avgzero <- ppc_stat(Y_obs = Y, list_Y_ppc = list_yppc,
                        stat_fun = avg_zero)
p_avgzero_den <- ggplot(data = res_avgzero$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = res_avgzero$t_obs, col = "black", linetype = "dashed") +
  labs(x = "Average proportion of zeros", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_avgzero_hist <- ggplot(data = res_avgzero$df, aes(x = x)) +
  facet_wrap(~model, nrow = 3) +
  geom_histogram(aes(y = after_stat(density)), bins = 40L, fill = "grey80",
                 col = "grey") +
  geom_vline(xintercept = res_avgzero$t_obs, col = "black", linetype = "dashed") +
  # scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  # geom_vline(xintercept = avg_zero(Y = Y_train), col = "red") +
  labs(x = "Average proportion of zeros", y = "Density")
p_avgzero_bp <- ggplot(data = res_avgzero$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_avgzero$t_obs, col = "black") +
  labs(x = "", y = "Average proportion of zeros")
# p_total_zero


# Multivariate ZI ---------------------------------------------------------
res_zi <- ppc_stat(Y_obs = Y, list_Y_ppc = list_yppc,
                   stat_fun = zi_multinomial)
p_zi_den <- ggplot(data = res_zi$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.5, show.legend = FALSE) +
  geom_vline(xintercept = res_zi$t_obs, col = "black", linetype = "dashed") +
  labs(x = "ZI", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_zi_hist <- ggplot(data = res_zi$df, aes(x = x, after_stat(density))) +
  facet_wrap(~model, nrow = 3) +
  geom_histogram(bins = 40L, fill = "grey80", col = "grey") +
  geom_vline(xintercept = res_zi$t_obs, col = "black", linetype = "dashed") +
  # geom_vline(xintercept = zi_multinomial(Y = Y_train), col = "red") +
  labs(x = "ZI", y = "Density")
p_zi_bp <- ggplot(data = res_zi$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_zi$t_obs, col = "black") +
  labs(x = "", y = "ZI")


# Get the relative counts to compute the entropy -------------------------------
list_yppc_rel <- list(zanicc:::.normalise_composition(list_yppc$`ZANIM-BART`),
                      zanicc:::.normalise_composition(list_yppc$`ZANIM-LN-BART`),
                      zanicc:::.normalise_composition(list_yppc$`ML-BART`),
                      zanicc:::.normalise_composition(list_yppc$`MLN-BART`),
                      zanicc:::.normalise_composition(list_yppc$`ZIDM-bvs`),
                      zanicc:::.normalise_composition(list_yppc$`DM-bvs`))
names(list_yppc_rel) <- models_label

# Entropy ----------------------------------------------------------------------
res_entropy <- ppc_stat(Y_obs = Y_rel, list_Y_ppc = list_yppc_rel,
                        stat_fun = shannon_entropy)

p_entropy_den <- ggplot(data = res_entropy$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.5, show.legend = FALSE) +
  geom_vline(xintercept = res_entropy$t_obs, col = "black", linetype = "dashed") +
  labs(x = "Entropy", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))

p_entropy_hist <- ggplot(data = res_entropy$df, aes(x = x)) +
  facet_wrap(~model, nrow = 3) +
  geom_histogram(aes( y = after_stat(density)), bins = 40L, fill = "grey80",
                 col = "grey") +
  geom_vline(xintercept = res_entropy$t_obs, col = "black", linetype = "dashed") +
  labs(x = "Entropy", y = "Density")

p_entropy_bp <- ggplot(data = res_entropy$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_entropy$t_obs, col = "black") +
  labs(x = "", y = "Entropy")

# Grid -------------------------------------------------------------------------
p_grid_hist <- plot_grid(p_mdi_hist, p_entropy_hist, p_zi_hist, nrow = 1,
                         align = "hv", labels = "AUTO")
save_plot(filename = file.path(path_results, "ppcs_hists2.pdf"),
          plot = p_grid_hist, base_height = 10)

pvalues <- rbind(res_mcv$pvalues, res_mdi$pvalues, res_entropy$pvalues,
                 res_avgzero$pvalues, res_zi$pvalues)
colnames(pvalues) <- models_label
rownames(pvalues) <- c("MCV", "MDI", "Entropy", "Avg. zero", "ZI")

tab_pvalues_times <- rbind(pvalues, times)
t(tab_pvalues_times)
print(xtable(t(tab_pvalues_times)[, -1], digits = c(0, rep(3, 4), 2)),
      include.rownames = TRUE, sanitize.text.function = force)


# Univariate qq-plots -----------------------------------------------------
len_probs <- nrow(Y)
probs <- seq(0, 1, length.out = len_probs)

get_qq <- function(Y_rep, probs) {
  qs_rep <- apply(Y_rep, 1, quantile, probs = probs, names = FALSE)
  q_med <- apply(qs_rep, 1, median)
  q_lo <- apply(qs_rep, 1, quantile, probs = 0.025)
  q_up <- apply(qs_rep, 1, quantile, probs = 0.975)
  data.frame(med = q_med, lo = q_lo, up = q_up)
}
list_plots <- vector("list", d)
for (j in seq_len(d)) {
  cat(j, "of", d, "\n")
  q_obs <- quantile(Y_rel[, j], probs = probs, names = FALSE)
  qq_ml <- get_qq(Y_rep = list_yppc_rel$`ML-BART`[,,j], probs = probs)
  qq_mln <- get_qq(Y_rep = list_yppc_rel$`MLN-BART`[,,j], probs = probs)
  qq_zanim <- get_qq(Y_rep = list_yppc_rel$`ZANIM-BART`[,,j], probs = probs)
  qq_zanim_ln <- get_qq(Y_rep = list_yppc_rel$`ZANIM-LN-BART`[,,j], probs = probs)
  qq_dm <- get_qq(Y_rep = list_yppc_rel$`DM-bvs`[,,j], probs = probs)
  qq_zidm <- get_qq(Y_rep = list_yppc_rel$`ZIDM-bvs`[,,j], probs = probs)
  # Construct data frame
  df <- rbind(qq_ml, qq_mln, qq_zanim, qq_zanim_ln, qq_zidm, qq_dm)
  df$obs <- rep(q_obs, times = 6L)
  df$model <- rep(c("ML-BART", "MLN-BART", "ZANIM-BART", "ZANIM-LN-BART",
                    "ZIDM-bvs", "DM-bvs"),
                  each = len_probs)
  df$model <- forcats::fct_relevel(df$model, "ZANIM-BART", "ZANIM-LN-BART",
                                   "ML-BART", "MLN-BART",
                                   "ZIDM-bvs", "DM-bvs")
  p_qq <- ggplot(df, aes(x = med, y = obs)) +
    facet_wrap(~ model) +
    geom_point(size = 1.0) +
    geom_abline(slope = 1, intercept = 0, col = "black", linetype = "dashed") +
    geom_ribbon(aes(xmin = lo, xmax = up), fill = "grey67", alpha = 0.4) +
    labs(x = "Theoretical quantiles", y = "Empirical quantiles") +
    ggtitle(taxa_names[j])
  save_plot(filename = file.path(path_results, paste0("qq_", taxa_names[j], ".png")),
            plot = p_qq, bg = "white", base_height = 10)
  list_plots[[j]] <- p_qq
}
p_grid <- plot_grid(plotlist = list_plots)
save_plot(filename = file.path(path_results, "qq_plots.png"),
          plot = p_grid, bg = "white", base_height = 10)

# Compare number of leaves -----------------------------------------------------

tab_leaves_count <- cbind(ml_bart = colMeans(ml_bart$avg_leaves),
                          mln_bart = colMeans(mln_bart$avg_leaves),
                          zanim_bart = colMeans(zanim_bart$avg_leaves_theta),
                          zanim_ln_bart = colMeans(zanim_ln_bart$avg_leaves_theta))
rownames(tab_leaves_count) <- taxa_names

tab_leaves_zi <- cbind(zanim_bart = colMeans(zanim_bart$avg_leaves_zeta),
                       zanim_ln_bart = colMeans(zanim_ln_bart$avg_leaves_zeta))
rownames(tab_leaves_zi) <- taxa_names

abundance_order <- order(colMeans(Y), decreasing = TRUE)
tab_leaves_count[abundance_order, ]

apply(tab_leaves_count, 1, function(x) colnames(tab_leaves_count)[which.max(x)])


# Frob --------------------------------------------------------------------

frob_chain_ml_bart <- compute_frob_chain(Y_rel, draws = ml_bart$draws_theta)
frob_chain_mln_bart <- compute_frob_chain(Y_rel, draws = mln_bart$draws_abundance)
frob_chain_zanim_bart <- compute_frob_chain(Y_rel, draws = zanim_bart$draws_abundance)
frob_chain_zanim_ln_bart <- compute_frob_chain(Y_rel, draws = zanim_ln_bart$draws_abundance)
frob_chain_dm_reg <- compute_frob_chain(Y_rel, draws = dm_bvs$varthetas)
frob_chain_zidm_reg <- compute_frob_chain(Y_rel, draws = zidm_bvs$varthetas)
df <- data.frame(kl = c(frob_chain_ml_bart, frob_chain_mln_bart, frob_chain_zanim_bart,
                        frob_chain_zanim_ln_bart, frob_chain_zidm_reg, frob_chain_dm_reg),
                 model = rep(c("ML-BART", "MLN-BART", "ZANIM-BART", "ZANIM-LN-BART",
                               "ZIDM-bvs", "DM-bvs"), each = NDPOST))
df$iteration <- rep(seq_len(NDPOST), times = 6)
df$model <- forcats::fct_relevel(df$model,
                                 "ZANIM-BART", "ZANIM-LN-BART", "ML-BART", "MLN-BART",
                                 "ZIDM-bvs", "DM-bvs")
p <- ggplot(data = df, aes(x = iteration, y = frob)) +
  facet_wrap(~model, nrow = 2) +
  geom_line() +
  labs(x = "Iteration", y = "FROB")
save_plot(filename = file.path(path_results, "frob_vartheta.pdf"),
          plot = p, base_height = 10)

ess_s <- cbind(
  ml_bart = coda::effectiveSize(coda::as.mcmc(frob_chain_ml_bart)),
  mln_bart = coda::effectiveSize(coda::as.mcmc(frob_chain_mln_bart)),
  zanim_bart = coda::effectiveSize(coda::as.mcmc(frob_chain_zanim_bart)),
  zanim_ln_bart = coda::effectiveSize(coda::as.mcmc(frob_chain_zanim_ln_bart)),
  zidm_bvs = coda::effectiveSize(coda::as.mcmc(frob_chain_zidm_reg)),
  dm_bvs = coda::effectiveSize(coda::as.mcmc(frob_chain_dm_reg))
)


# Variable selection -----------------------------------------------------------

mppi_count_ml <- apply(ml_bart$varcount > 0, c(1, 2), mean)
mppi_count_mln <- apply(mln_bart$varcount > 0, c(1, 2), mean)
mppi_count_zanim <- apply(zanim_bart$varcount_theta > 0, c(1, 2), mean)
mppi_count_zanim_ln <- apply(zanim_ln_bart$varcount_theta > 0, c(1, 2), mean)

# Plot count MPPI
len <- length(mppi_count_zanim)
data_mppi <- data.frame(mppi = c(mppi_count_ml, mppi_count_mln,
                                 mppi_count_zanim,
                                 mppi_count_zanim_ln,
                                 zidm_bvs$mppi_count,
                                 dm_bvs$mppi_count),
                        index = rep(seq_len(length.out = len), times = 6L),
                        category_index = rep(rep(1:d, each = ncol(X)), times = 6L),
                        model = rep(c("ML-BART", "MLN-BART",
                                      "ZANIM-BART", "ZANIM-LN-BART",
                                      "ZIDM-bvs", "DM-bvs"), each = len))
data_mppi$model <- forcats::fct_relevel(data_mppi$model, c("ZANIM-BART",
                                                           "ZANIM-LN-BART",
                                                           "ML-BART", "MLN-BART",
                                                           "ZIDM-bvs", "DM-bvs"))

data_mppi <- data_mppi |>
  dplyr::arrange(model, -mppi) |>
  dplyr::group_by(model) |>
  dplyr::mutate(index2 = seq_len(dplyr::n()))
head(data_mppi)

p_mppi_count <- ggplot(data_mppi, aes(x = index2, y = mppi)) +
  facet_wrap(~model, nrow = 2) +
  geom_point(show.legend = FALSE) +
  geom_abline(slope = 0, intercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  labs(x = "Taxa/Covariate Index", y = "MPPI")
save_plot(filename = file.path(path_results, "mppi_count.pdf"),
          plot = p_mppi_count, bg = "white", base_height = 10)

th <- 0.5
tab_count <- cbind(zidm = colSums(zidm_bvs$mppi_count > th),
                   dm = colSums(dm_bvs$mppi_count > th),
                   ml_bart = colSums(mppi_count_ml > th),
                   mln_bart = colSums(mppi_count_mln > th),
                   zanim_bart = colSums(mppi_count_zanim > th),
                   zanim_ln_bart = colSums(mppi_count_zanim_ln > th)
)
rownames(tab_count) <- taxa_names
colSums(tab_count)
colSums(tab_count > 0)

mppi_zi_zidm <- zidm_bvs$mppi_zi
mppi_zi_zanim <- apply(zanim_bart$varcount_zeta > 0, c(1, 2), mean)
mppi_zi_zanim_ln <- apply(zanim_ln_bart$varcount_zeta > 0, c(1, 2), mean)

data_mppi_zi <- data.frame(mppi = c(mppi_zi_zanim_ln, mppi_zi_zanim, mppi_zi_zidm),
                           index = rep(seq_len(length.out = len), times = 3L),
                           model = rep(c("ZANIM-LN-BART",
                                         "ZANIM-BART",
                                         "ZIDM-bvs"), each = len))
data_mppi_zi <- data_mppi_zi |>
  dplyr::arrange(model, -mppi) |>
  dplyr::group_by(model) |>
  dplyr::mutate(index2 = seq_len(dplyr::n()))
data_mppi_zi$model <- forcats::fct_relevel(data_mppi_zi$model, c("ZANIM-BART",
                                                                 "ZANIM-LN-BART",
                                                                 "ZIDM-bvs"))

p_mppi_zi <- ggplot(data_mppi_zi, aes(x = index2, y = mppi)) +
  facet_wrap(~model) +
  geom_point() +
  geom_abline(slope = 0, intercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  labs(x = "Taxa/Covariate Index", y = "MPPI")
save_plot(filename = file.path(path_results, "mppi_zi.pdf"), plot = p_mppi_zi,
          bg = "white", base_height = 10)

th <- 0.98
tab_zi <- cbind(zidm = colSums(zidm_bvs$mppi_zi > th),
                zanim_bart = colSums(mppi_zi_zanim > th),
                zanim_ln_bart = colSums(mppi_zi_zanim_ln > th))
rownames(tab_zi) <- taxa_names
colSums(tab_zi)
colSums(tab_count > 0)


# Heatmap with variable importance ----------------------------------------

# Adding coariates names
rownames(mppi_count_zanim_ln) <- covariate_names
rownames(mppi_zi_zanim_ln) <- covariate_names

# Use the default
mppi_count <- t(mppi_count_zanim_ln[, sort(taxa_names)])
o <- seriate(mppi_count, method = "Heatmap", margin = 2)
p_heatmap_mppi_count <- ggpimage(x = mppi_count, order = o,
                                 row_labels = TRUE, col_labels = TRUE)
p_heatmap_mppi_count <- p_heatmap_mppi_count +
  colorspace::scale_fill_continuous_divergingx(palette = "RdYlBu", limits = c(0, 1)) +
  guides(fill = guide_colourbar(barwidth = 10))

save_plot(filename = file.path(path_results, "prob_inclusion_count__zanim_ln.pdf"),
          plot = p_heatmap_mppi_count, base_height = 10, base_width = 20)

# Do the same for the structural zero part
mppi_zi <- t(mppi_zi_zanim_ln[, sort(taxa_names)])
o <- seriate(mppi_zi, method = "Heatmap", seriation_method = "HC_complete", margin = 2)
p_heatmap_mppi_zi <- ggpimage(x = mppi_zi, order = o, row_labels = TRUE, col_labels = TRUE)
p_heatmap_mppi_zi <- p_heatmap_mppi_zi +
  colorspace::scale_fill_continuous_divergingx(palette = "RdYlBu", limits = c(0, 1)) +
  guides(fill = guide_colourbar(barwidth = 10))
save_plot(filename = file.path(path_results, "prob_inclusion_zi__zanim_ln.pdf"),
          plot = p_heatmap_mppi_zi, base_height = 10, base_width = 20)

# Check important covariates ----------------------------------------------
thr1 <- 0.98
thr2 <- 0.98
important_cov_count <- apply(mppi_count_zanim_ln, 2, function(x) covariate_names[which(x > thr1)])
important_cov_zi <- apply(mppi_zi_zanim_ln, 2, function(x) covariate_names[which(x > thr2)])
names(important_cov_zi) <- names(important_cov_count) <- taxa_names

total_covariates_per_taxa <- cbind(count = sapply(important_cov_count, length),
                                   zi = sapply(important_cov_zi, length))

freq_covariates_theta <- sort(table(unlist(important_cov_count)), dec = TRUE)
freq_covariates_zeta <- sort(table(unlist(important_cov_zi)), dec = TRUE)



# Additive summaries for all taxa ----------------------------------------------
for (j in seq_len(d)) {
  chosen_taxa <- taxa_names[j]
  cat(j, chosen_taxa, "\n")

  # top 10 important covariates for the count component
  mppi_count_taxa <- mppi_count_zanim_ln[, j]
  names(mppi_count_taxa) <- covariate_names
  mppi_count_taxa <- sort(mppi_count_taxa, dec = TRUE)
  covariates_count <- names(mppi_count_taxa)[1:10]

  # top 6 important covariates for the ZI component
  mppi_zi_taxa <- mppi_zi_zanim_ln[, j]
  names(mppi_zi_taxa) <- covariate_names
  mppi_zi_taxa <- sort(mppi_zi_taxa, dec = TRUE)
  covariates_zi <- names(mppi_zi_taxa)[1:6]

  # Get the projections
  fit_gam_count <- gam_additive_summary(X = X[, covariates_count, drop = FALSE],
                                        f_samples = stats::qlogis(zanim_ln_bart$draws_theta[,j,]))
  fit_gam_zi <- gam_additive_summary(X = X[, covariates_zi, drop = FALSE],
                                     f_samples = stats::qnorm(zanim_ln_bart$draws_zeta[,j,]))

  # Plot only the effects which has MPPI >= 0.98
  p_count <- fit_gam_count$partial_effects |>
    dplyr::filter(term %in% covariates_count[mppi_count_taxa >= 0.98]) |>
    plot_partial_effects() +
    geom_hline(yintercept = 0) +
    ggtitle(paste0("summary R2: ", round(mean(fit_gam_count$summaryRsq), 3)))

  # Plot only the effects which has MPPI >= 0.4 (as ZI identifies fewer covariates)
  p_zi <- fit_gam_zi$partial_effects |>
    dplyr::filter(term %in% covariates_zi[mppi_zi_taxa >= 0.40]) |>
    plot_partial_effects() +
    geom_hline(yintercept = 0) +
    ggtitle(paste0("summary R2: ", round(mean(fit_gam_zi$summaryRsq), 3)))

  save_plot(filename = file.path(path_results, paste0("partial_effects_count__", chosen_taxa, ".png")),
            plot = p_count, base_height = 8, bg = "white")
  save_plot(filename = file.path(path_results, paste0("partial_effects_zi__", chosen_taxa, ".png")),
            plot = p_zi, base_height = 8, bg = "white")

}



# Additive summaries for chosen taxa -------------------------------------------
chosen_taxa <- "Prevotella"
id_taxa <- which(taxa_names %in% chosen_taxa)

# Chosen covariates for the count component
# covariates_count <- unname(unlist(important_cov_count[chosen_taxa]))
mppi_count_taxa <- mppi_count_zanim_ln[, id_taxa]
names(mppi_count_taxa) <- covariate_names
mppi_count_taxa <- sort(mppi_count_taxa, dec = TRUE)
covariates_count <- names(mppi_count_taxa)[1:10]

# Chosen covariates for the ZI component
# covariates_zi <- unname(unlist(important_cov_zi[chosen_taxa]))
mppi_zi_taxa <- mppi_zi_zanim_ln[, id_taxa]
names(mppi_zi_taxa) <- covariate_names
mppi_zi_taxa <- sort(mppi_zi_taxa, dec = TRUE)
covariates_zi <- names(mppi_zi_taxa)[1:2]

# Get the projections
fit_gam_count <- gam_additive_summary(X = X[, covariates_count, drop = FALSE],
                                      f_samples = stats::qlogis(zanim_ln_bart$draws_theta[,id_taxa,]))
fit_gam_zi <- gam_additive_summary(X = X[, covariates_zi, drop = FALSE],
                                   f_samples = stats::qnorm(zanim_ln_bart$draws_zeta[,id_taxa,]))

quantile(fit_gam_count$summaryRsq)
quantile(fit_gam_zi$summaryRsq)
mean(fit_gam_count$summaryRsq)
mean(fit_gam_zi$summaryRsq)

chosen_count <- c("vfat", "iron_wo", "cys", "germ", "uisor", "udlp", "pro710")
chosen_zi <- c("gid")
mapped_nutrients <- c(cys = "Cystine", gid = "Glycemic Index",
                      iron_wo = "Iron w/o vit. pills",
                      germ = "Germ Scores",
                      uisor = "Isorhamnetin, flavonol",
                      udlp = "Delphinidin, anthocyanidin",
                      pro710 = "Proanthocyanidin, 7-10mers",
                      vfat = "Vegetable fat")

data_partial_effects <- dplyr::filter(fit_gam_count$partial_effects,
                                      term %in% chosen_count) |>
  dplyr::mutate(component = "count") |>
  dplyr::bind_rows(dplyr::filter(fit_gam_zi$partial_effects, term %in% chosen_zi) |>
                     dplyr::mutate(component = "structural zero"))
head(data_partial_effects)

order_ <- c(
  "Cystine", "Delphinidin, anthocyanidin", "Germ Scores",
  "Iron w/o vit. pills", "Isorhamnetin, flavonol", "Proanthocyanidin, 7-10mers",
  "Vegetable fat", "Glycemic Index"
)
data_partial_effects$term_labels <- mapped_nutrients[data_partial_effects$term]
data_partial_effects$term_labels <- forcats::fct_relevel(data_partial_effects$term_labels,
                                                         order_)

data_covariates <- as.data.frame(X[, c(chosen_count, chosen_zi)])
data_covariates$id <- seq_len(nrow(data_covariates))
data_covariates <- tidyr::pivot_longer(data_covariates, cols = -id, names_to = "term", values_to = "x")
data_covariates$term_labels <- mapped_nutrients[data_covariates$term]

p_effects <- ggplot(data_partial_effects, aes(x = x, y = f_mean)) +
  geom_hline(yintercept = 0) +
  facet_wrap(~term_labels, scale = "free", nrow = 2) +
  geom_ribbon(aes(x, ymin = f_lo95, ymax = f_hi80, col = component,
                  fill = component), alpha = 0.3) +
  geom_line(aes(x, f_mean, col = component)) +
  geom_rug(aes(x, f_mean), col = "black", sides = "b", alpha = 0.5) +
  # geom_rug(data = data_covariates, mapping = aes(x = x, y = NA_real_),
  #          col = "black", sides = "b", alpha = 0.5) +
  labs(x = "Covariate values", y = "Partial effect", fill = "Component", col = "Component") +
  scale_color_manual(values = c("dodgerblue", "orange")) +
  scale_fill_manual(values = c("dodgerblue", "orange")) +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  scale_y_continuous(breaks = scales::pretty_breaks(6))
save_plot(filename = file.path(path_results, "partial_effects_prevotella.pdf"),
          plot = p_effects, base_aspect_ratio = 1.537, base_height = 9)
