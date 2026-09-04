rm(list = ls())
library(zanicc)
library(ggplot2)
library(cowplot)
source("./utils/ppc.R")
source("./utils/get_legend.R")
theme_set(
  theme_cowplot(font_size = 16, font_family = "Palatino") +
    background_grid() +
    theme(text = element_text(family = "Palatino", size = 16),
          legend.position = "top")
)

data_set <- "test"

path_local <- "./pollen/"
path_results <- file.path(path_local, "results", data_set)

NDPOST <- 5000L

# Directory with results
dir_ml_bart <- file.path(path_local, "mult_bart", data_set)
dir_mln_bart <- file.path(path_local, "mult_ln_bart",  data_set)
dir_zanim_bart <- file.path(path_local, "zanim_bart", data_set)
dir_zanim_ln_bart <- file.path(path_local, "zanim_ln_bart", data_set)
dir_zanidm_reg <- file.path(path_local, "zanidm_reg", data_set)
dir_dm_reg <- file.path(path_local, "dm_reg", data_set)

# Load data
tmp <- readRDS(file.path(path_local, "data", paste0("pollen_data_", data_set, ".rds")))
Y_obs <- tmp$Y
# tmp <- readRDS(file.path(path_local, "data", paste0("pollen_data_", "train", ".rds")))
# Y_train <- tmp$Y
d <- ncol(Y_obs)
taxa_names <- colnames(Y_obs)
rm(tmp);gc()

tab_stats <- cbind(mean = colMeans(pollen_data$Y),
                   di = apply(pollen_data$Y, 2, var) / colMeans(pollen_data$Y),
                   prop0 = colMeans(pollen_data$Y == 0),
                   zi = apply(pollen_data$Y, 2, zi_binomial,
                              N = rowSums(pollen_data$Y)))
tab_stats

gdi(Y_obs)
mcv(Y_obs)
mdi(Y_obs)

# Load the PPD
y_ml_bart <- readRDS(file.path(dir_ml_bart, "y_ppc.rds"))
y_mln_bart <- readRDS(file.path(dir_mln_bart, "y_ppc.rds"))
y_zanim_bart <- readRDS(file.path(dir_zanim_bart, "y_ppc.rds"))
y_zanim_ln_bart <- readRDS(file.path(dir_zanim_ln_bart, "y_ppc.rds"))
y_zanidm_reg <- readRDS(file.path(dir_zanidm_reg, "y_ppc.rds"))
y_dm_reg <- readRDS(file.path(dir_dm_reg, "y_ppc.rds"))

models_label <- c("ZANIM-BART", "ZANIM-LN-BART", "ML-BART", "MLN-BART",
                  "ZANIDM-reg", "DM-reg")
list_yppc <- list(y_zanim_bart, y_zanim_ln_bart, y_ml_bart, y_mln_bart,
                  y_zanidm_reg, y_dm_reg)
names(list_yppc) <- models_label

# Multivariate CV ---------------------------------------------------------
res_mcv <- ppc_stat(Y_obs = Y_obs, list_Y_ppc = list_yppc, stat_fun = mcv)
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
res_mdi <- ppc_stat(Y_obs = Y_obs, list_Y_ppc = list_yppc, stat_fun = mdi)
p_mdi_den <- ggplot(data = res_mdi$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = res_mdi$t_obs, col = "black", linetype = "dashed") +
  labs(x = "MDI", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_mdi_hist <- ggplot(data = res_mdi$df, aes(x = x, after_stat(density))) +
  facet_wrap(~model) +
  geom_histogram(bins = 40L, fill = "grey80", col = "black") +
  geom_vline(xintercept = res_mdi$t_obs, col = "black") +
  # geom_vline(xintercept = mdi(Y = Y_train), col = "red") +
  labs(x = "MDI", y = "Density")
p_mdi_bp <- ggplot(data = res_mdi$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_mdi$t_obs, col = "black") +
  labs(x = "", y = "MDI")

# Avg total zero ---------------------------------------------------------------
avg_zero <- function(Y) mean(Y == 0)
res_avgzero <- ppc_stat(Y_obs = Y_obs, list_Y_ppc = list_yppc,
                        stat_fun = avg_zero)
p_avgzero_den <- ggplot(data = res_avgzero$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.4, show.legend = FALSE) +
  geom_vline(xintercept = res_avgzero$t_obs, col = "black", linetype = "dashed") +
  labs(x = "Proportion of zeros", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_avgzero_hist <- ggplot(data = res_avgzero$df, aes(x = x)) +
  facet_wrap(~model) +
  geom_histogram(aes(y = after_stat(density)), bins = 40L, fill = "grey80",
                 col = "black") +
  geom_vline(xintercept = res_avgzero$t_obs, col = "black") +
  scale_x_continuous(breaks = scales::pretty_breaks(6)) +
  # geom_vline(xintercept = avg_zero(Y = Y_train), col = "red") +
  labs(x = "Proportion of zeros", y = "Density")
p_avgzero_bp <- ggplot(data = res_avgzero$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_avgzero$t_obs, col = "black") +
  labs(x = "", y = "Proportion of zeros")
# p_total_zero


# Multivariate ZI ---------------------------------------------------------
res_zi <- ppc_stat(Y_obs = Y_obs, list_Y_ppc = list_yppc,
                   stat_fun = zi_multinomial)
p_zi_den <- ggplot(data = res_zi$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.5, show.legend = FALSE) +
  geom_vline(xintercept = res_zi$t_obs, col = "black", linetype = "dashed") +
  labs(x = "ZI", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))
p_zi_hist <- ggplot(data = res_zi$df, aes(x = x, after_stat(density))) +
  facet_wrap(~model) +
  geom_histogram(bins = 40L, fill = "grey80", col = "black") +
  geom_vline(xintercept = res_zi$t_obs, col = "black") +
  # geom_vline(xintercept = zi_multinomial(Y = Y_train), col = "red") +
  labs(x = "ZI", y = "Density")
p_overall_zi_bp <- ggplot(data = res_zi$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_zi$t_obs, col = "black") +
  labs(x = "", y = "ZI")
# p_overall_zi

# Get the relative counts to compute the entropy -------------------------------
list_yppc_rel <- list(zanicc:::.normalise_composition(y_zanim_bart),
                      zanicc:::.normalise_composition(y_zanim_ln_bart),
                      zanicc:::.normalise_composition(y_ml_bart),
                      zanicc:::.normalise_composition(y_mln_bart),
                      zanicc:::.normalise_composition(y_zanidm_reg),
                      zanicc:::.normalise_composition(y_dm_reg))
names(list_yppc_rel) <- models_label
# Same for the data
# Y_train <- sweep(Y_train, 1, rowSums(Y_train), "/")
Y_obs_rel <- sweep(Y_obs, 1, rowSums(Y_obs), "/")

# Entropy ----------------------------------------------------------------------
res_entropy <- ppc_stat(Y_obs = Y_obs_rel, list_Y_ppc = list_yppc_rel,
                        stat_fun = shannon_entropy)

p_entropy_den <- ggplot(data = res_entropy$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.5, show.legend = FALSE) +
  geom_vline(xintercept = res_entropy$t_obs, col = "black", linetype = "dashed") +
  labs(x = "Entropy", y = "Density", fill = "") +
  scale_x_continuous(breaks = scales::pretty_breaks(6))

p_entropy_hist <- ggplot(data = res_entropy$df, aes(x = x)) +
  facet_wrap(~model) +
  geom_histogram(aes( y = after_stat(density)), bins = 40L, fill = "grey80",
                 col = "black") +
  # geom_rug(aes(x=x)) +
  geom_vline(xintercept = res_entropy$t_obs, col = "black") +
  # geom_vline(xintercept = shannon_entropy(Y = Y_train), col = "red") +
  labs(x = "Entropy", y = "Density")

p_entropy_bp <- ggplot(data = res_entropy$df, aes(x = model, y = x)) +
  geom_boxplot() +
  geom_hline(yintercept = res_entropy$t_obs, col = "black") +
  labs(x = "", y = "Shannon entropy")
# p_entropy

# Grid -------------------------------------------------------------------------

height <- 9
textwidth <- 0.82
ratio <- 1.537
width <- height * ratio
newheight <- (width * textwidth)/ratio

p_grid <- plot_grid(p_mdi_hist, p_entropy_hist, p_avgzero_hist, p_zi_hist,
                    align = "hv", labels = "A")
p_grid_bp <- plot_grid(p_mdi_bp, p_entropy_bp, p_avgzero_bp, p_overall_zi_bp,
                       align = "hv", labels = "A")

save_plot(filename = file.path(path_results, "ppcs_hists_holdout.pdf"),
          plot = p_grid, base_height = newheight, base_width = width, )
save_plot(filename = file.path(path_results, "ppcs_bps_holdout.pdf"),
          plot = p_grid_bp, base_height = newheight, base_width = width)

# Get the legend
p <- ggplot(data = res_entropy$df, aes(x = x)) +
  geom_density(aes(fill = model), alpha = 0.5, show.legend = TRUE) +
  guides(fill = guide_legend(nrow = 1)) +
  labs(fill = "") +
  theme(text = element_text(size = 12))
p_legend <- .get_legend(p)

p_all <- plot_grid(p_mdi_den, p_entropy_den, p_avgzero_den, p_zi_den,
                   align = "v", axis = "b", labels = "AUTO")
p_grid_den <- plot_grid(p_legend, p_all, ncol = 1, rel_heights = c(0.05, 1))
save_plot(filename = file.path(path_results, "ppcs_dens_holdout_mdi.pdf"),
          plot = p_grid_den, base_height = 8)
p_all2 <- plot_grid(p_mcv_den, p_entropy_den, p_avgzero_den, p_zi_den,
                    align = "v", axis = "b", labels = "AUTO")
p_grid_den2 <- plot_grid(p_legend, p_all2, ncol = 1, rel_heights = c(0.05, 1))
save_plot(filename = file.path(path_results, "ppcs_dens_holdout_mcv.pdf"),
          plot = p_grid_den2, base_height = 8)

pvalues <- rbind(res_mcv$pvalues, res_mdi$pvalues, res_entropy$pvalues,
                 res_avgzero$pvalues, res_zi$pvalues)
colnames(pvalues) <- models_label
rownames(pvalues) <- c("MCV", "MDI", "Entropy", "Avg. zero", "ZI")

# Univariate qq-plots -----------------------------------------------------
# dim(y_zanim_bart)
len_probs <- 200L #nrow(Y)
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
  q_obs <- quantile(Y_obs_rel[, j], probs = probs, names = FALSE)
  qq_ml <- get_qq(Y_rep = list_yppc_rel$`ML-BART`[,,j], probs = probs)
  qq_mln <- get_qq(Y_rep = list_yppc_rel$`MLN-BART`[,,j], probs = probs)
  qq_zanim <- get_qq(Y_rep = list_yppc_rel$`ZANIM-BART`[,,j], probs = probs)
  qq_zanim_ln <- get_qq(Y_rep = list_yppc_rel$`ZANIM-LN-BART`[,,j], probs = probs)
  qq_dm <- get_qq(Y_rep = list_yppc_rel$`DM-reg`[,,j], probs = probs)
  qq_zanidm <- get_qq(Y_rep = list_yppc_rel$`ZANIDM-reg`[,,j], probs = probs)
  # Construct data frame
  df <- rbind(qq_ml, qq_mln, qq_zanim, qq_zanim_ln, qq_zanidm, qq_dm)
  df$obs <- rep(q_obs, times = 6L)
  df$model <- rep(c("ML-BART", "MLN-BART", "ZANIM-BART", "ZANIM-LN-BART",
                    "ZANIDM-reg", "DM-reg"),
                  each = len_probs)
  df$model <- forcats::fct_relevel(df$model, "ZANIM-BART", "ZANIM-LN-BART",
                                   "ML-BART", "MLN-BART",
                                   "ZANIDM-reg", "DM-reg")
  p_qq <- ggplot(df, aes(x = med, y = obs)) +
    facet_wrap(~ model) +
    geom_point(size = 1.0) +
    geom_abline(slope = 1, intercept = 0, col = "black", linetype = "dashed") +
    geom_ribbon(aes(xmin = lo, xmax = up), fill = "grey67", alpha = 0.4) +
    # geom_errorbar(aes(xmin = lo, xmax = up), width = 0, orientation = "y") +
    labs(x = "Theoretical quantiles", y = "Empirical quantiles") +
    # scale_x_continuous(limits = c(0, 1)) +
    # scale_y_continuous(limits = c(0, 1)) +
    ggtitle(taxa_names[j])
  cowplot::save_plot(filename = file.path(path_results, paste0("qq_", taxa_names[j], ".png")),
                     plot = p_qq, bg = "white", base_height = 10)
  list_plots[[j]] <- p_qq
}

# p_grid <- cowplot::plot_grid(plotlist = list_plots[order(taxa_names)], ncol = 7)
# cowplot::save_plot(filename = file.path(path_results, "qqplots.png"),
#                    plot = p_grid, bg = "white", base_height = 14)

um <- order(taxa_names)
p_grid1 <- cowplot::plot_grid(plotlist = list_plots[um[1:16]], ncol = 4)
cowplot::save_plot(filename = file.path(path_results, "qqplots_1_16.png"),
                   plot = p_grid1, bg = "white", base_height = 14)
p_grid2 <- cowplot::plot_grid(plotlist = list_plots[um[-(1:16)]], ncol = 4)
cowplot::save_plot(filename = file.path(path_results, "qqplots_17_28.png"),
                   plot = p_grid2, bg = "white", base_height = 14)

# chosen <- which(taxa_names %in% c("Betula", "Gramineae", "Picea", "Pinus.D"))
chosen <- which(taxa_names %in% c("Olea", "Phillyrea", "Picea", "Pinus.D"))
list_plots <- vector("list", length = length(chosen))
for (k in seq_along(chosen)) {
  j <- chosen[k]
  cat(k, "of", length(chosen), "\n")
  q_obs <- quantile(Y_obs_rel[, j], probs = probs, names = FALSE)
  qq_ml <- get_qq(Y_rep = list_yppc_rel$`ML-BART`[,,j], probs = probs)
  qq_mln <- get_qq(Y_rep = list_yppc_rel$`MLN-BART`[,,j], probs = probs)
  qq_zanim <- get_qq(Y_rep = list_yppc_rel$`ZANIM-BART`[,,j], probs = probs)
  qq_zanim_ln <- get_qq(Y_rep = list_yppc_rel$`ZANIM-LN-BART`[,,j], probs = probs)
  qq_dm <- get_qq(Y_rep = list_yppc_rel$`DM-reg`[,,j], probs = probs)
  qq_zanidm <- get_qq(Y_rep = list_yppc_rel$`ZANIDM-reg`[,,j], probs = probs)
  # Construct data frame
  df <- rbind(qq_ml, qq_mln, qq_zanim, qq_zanim_ln, qq_zanidm, qq_dm)
  df$obs <- rep(q_obs, times = 6L)
  df$model <- rep(c("ML-BART", "MLN-BART", "ZANIM-BART", "ZANIM-LN-BART",
                    "ZANIDM-reg", "DM-reg"),
                  each = len_probs)
  df$model <- forcats::fct_relevel(df$model, "ZANIM-BART", "ZANIM-LN-BART",
                                   "ML-BART", "MLN-BART",
                                   "ZANIDM-reg", "DM-reg")
  df <- df[order(df$obs),]
  gap <- diff(df$obs)
  df$group <- cumsum(c(TRUE, gap > quantile(gap, 0.9)))
  p_qq <- ggplot(df, aes(x = med, y = obs)) +
    facet_wrap(~ model) +
    geom_point(size = 1.0) +
    geom_abline(slope = 1, intercept = 0, col = "black", linetype = "dashed") +
    geom_ribbon(aes(xmin = lo, xmax = up, group = group), fill = "grey67", alpha = 1) +
    # geom_errorbar(aes(xmin = lo, xmax = up), width = 0, orientation = "y") +
    labs(x = "Theoretical quantiles", y = "Empirical quantiles") +
    # scale_x_continuous(limits = c(0, 1)) +
    # scale_y_continuous(limits = c(0, 1)) +
    ggtitle(taxa_names[j])
  list_plots[[k]] <- p_qq
}
p_grid <- plot_grid(plotlist = list_plots, ncol = 2)
save_plot(filename = file.path(path_results, "qqplots_chosen4.pdf"),
          plot = p_grid, base_height = 10)
