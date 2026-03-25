rm(list = ls())
library(xtable)
library(zanicc)
library(ggplot2)
library(cowplot)
library(seriation)
source("utils/get_legend.R")
# Plot theme
theme_set(
  theme_cowplot(font_size = 10, font_family = "Palatino") +
    background_grid() +
    theme(text = element_text(family = "Palatino", size = 10),
          legend.position = "top")
)

data_set <- "test"

path_local <- "./pollen"
path_results <- file.path(path_local, "results", data_set)

NDPOST <- 5000L

# Directory with results
dir_ml_bart <- file.path(path_local, "mult_bart", data_set)
dir_mln_bart <- file.path(path_local, "mult_ln_bart", data_set)
dir_zanim_bart <- file.path(path_local, "zanim_bart", data_set)
dir_zanim_ln_bart <- file.path(path_local, "zanim_ln_bart", data_set)
dir_zanidm_reg <- file.path(path_local, "zanidm_reg",, data_set)
dir_dm_reg <- file.path(path_local, "dm_reg", data_set)

# Load data
tmp <- readRDS(file.path(path_local, "data", paste0("pollen_data_", "test", ".rds")))
Y_test <- tmp$Y
d <- ncol(Y_test)
taxa_names <- colnames(Y_test)
rm(tmp);gc()

tab_stats <- cbind(mean = colMeans(pollen_data$Y),
                   di = apply(pollen_data$Y, 2, var) / colMeans(pollen_data$Y),
                   prop0 = colMeans(pollen_data$Y == 0),
                   zi = apply(pollen_data$Y, 2, zi_binomial,
                              N = rowSums(pollen_data$Y)))
tab_stats

# Load the posterior-predictive distributions
y_ml_bart <- readRDS(file.path(dir_ml_bart, "y_ppc.rds"))
y_mln_bart <- readRDS(file.path(dir_mln_bart, "y_ppc.rds"))
y_zanim_bart <- readRDS(file.path(dir_zanim_bart, "y_ppc.rds"))
y_zanim_ln_bart <- readRDS(file.path(dir_zanim_ln_bart, "y_ppc.rds"))
y_zanidm_reg <- readRDS(file.path(dir_zanidm_reg, "y_ppc.rds"))
y_dm_reg <- readRDS(file.path(dir_dm_reg, "y_ppc.rds"))

# Compute posterior mean correlation
empirical_cor <- cor(Y_test)
corr_ppc <- function(y_ppc) {
  tmp <- sapply(seq_len(dim(y_ppc)[1L]), function(k) cor(y_ppc[k,,]),
                simplify = "array")
  apply(tmp, c(1, 2), mean)
}
ml_corr <- corr_ppc(y_ppc = y_ml_bart)
mln_corr <- corr_ppc(y_ppc = y_mln_bart)
zanim_corr <- corr_ppc(y_ppc = y_zanim_bart)
zanim_ln_corr <- corr_ppc(y_ppc = y_zanim_ln_bart)
zanidm_corr <- corr_ppc(y_ppc = y_zanidm_reg)
dm_corr <- corr_ppc(y_ppc = y_dm_reg)

# Add taxa names
colnames(ml_corr) <- rownames(ml_corr) <- taxa_names
colnames(mln_corr) <- rownames(mln_corr) <- taxa_names
colnames(zanim_corr) <- rownames(zanim_corr) <- taxa_names
colnames(zanim_ln_corr) <- rownames(zanim_ln_corr) <- taxa_names
colnames(zanidm_corr) <- rownames(zanidm_corr) <- taxa_names
colnames(dm_corr) <- rownames(dm_corr) <- taxa_names


# Compare estimated against the empirical one
frob_res <- cbind(ml_bart = norm(empirical_cor - ml_corr, type = "F"),
      mln_bart = norm(empirical_cor - mln_corr, type = "F"),
      zanim_bart = norm(empirical_cor - zanim_corr, type = "F"),
      zanim_ln_bart = norm(empirical_cor - zanim_ln_corr, type = "F"),
      zanidm_reg = norm(empirical_cor - zanidm_corr, type = "F"),
      dm_reg = norm(empirical_cor - dm_corr, type = "F")
)
spec_res <- cbind(ml_bart = norm(empirical_cor - ml_corr, type = "1"),
      mln_bart = norm(empirical_cor - mln_corr, type = "1"),
      zanim_bart = norm(empirical_cor - zanim_corr, type = "1"),
      zanim_ln_bart = norm(empirical_cor - zanim_ln_corr, type = "1"),
      zanidm_reg = norm(empirical_cor - zanidm_corr, type = "1"),
      dm_reg = norm(empirical_cor - dm_corr, type = "1")
)
rv <- function(A, B) sum(A*B) / sqrt(sum(A*A)*sum(B*B))
rv_res <- cbind(ml_bart = rv(empirical_cor, ml_corr),
                mln_bart = rv(empirical_cor, mln_corr),
                zanim_bart = rv(empirical_cor, zanim_corr),
                zanim_ln_bart = rv(empirical_cor, zanim_ln_corr),
                zanidm_reg = rv(empirical_cor, zanidm_corr),
                dm_reg = rv(empirical_cor, dm_corr))
res <- rbind(rv_res, frob_res, spec_res)
rownames(res) <- c("RV", "Frobenius norm", "$\\ell_1$-norm")
colnames(res) <- c("ML-BART", "MLN-BART", "ZANIM-BART", "ZANIM-LN-BART",
                   "ZANIDM-reg", "DM-reg")
res
xtable(t(res), digits = c(0, rep(3, 3)))

# Plot with shared legend
o <- seriate(empirical_cor, "AOE")[1, ]
p_y <- ggpimage(x = empirical_cor, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                row_labels = TRUE, col_labels = FALSE)
p_ml <- ggpimage(x = ml_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                 row_labels = TRUE, col_labels = FALSE)
p_mln <- ggpimage(x = mln_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                  row_labels = TRUE, col_labels = FALSE)
p_zanim <- ggpimage(x = zanim_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                    row_labels = TRUE, col_labels = FALSE)
p_zanim_ln <- ggpimage(x = zanim_ln_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                       row_labels = TRUE, col_labels = FALSE)
p_zanidm <- ggpimage(x = zanidm_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                     row_labels = TRUE, col_labels = FALSE)
p_dm <- ggpimage(x = dm_corr, order = c(o, o), diag = FALSE, upper_tri = FALSE,
                 row_labels = TRUE, col_labels = FALSE)

p_y <- p_y +
  ggtitle("Empirical") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = guide_colourbar(barwidth = 10)) +
  theme(legend.position = "top")
p_legend <- .get_legend(p_y)
p_y <- p_y + guides(fill = "none")

p_ml <- p_ml +
  ggtitle("ML-BART") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = "none")

p_mln <- p_mln +
  ggtitle("MLN-BART") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = "none")

p_zanim <- p_zanim +
  ggtitle("ZANIM-BART") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = "none")

p_zanim_ln <- p_zanim_ln +
  ggtitle("ZANIM-LN-BART") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = "none")

p_zanidm <- p_zanidm +
  ggtitle("ZANIDM-reg") +
  scale_fill_gradient2(low = scales::muted("red"),
                       mid = "white",
                       high = scales::muted("blue"),
                       na.value = "white",
                       midpoint = 0,
                       limits = c(-0.5, 0.5),
                       labels = c(-0.5, -0.25, 0.0, 0.25, 0.5)) +
  guides(fill = "none")

p_all <- plot_grid(p_y, p_zanim, p_zanim_ln, p_ml, p_mln, p_zanidm, ncol = 3,
                   align = 'v', axis = 'b'
                   # labels = c("A", "B", "C", "D"), hjust = -5,
)
legend_centered <- ggdraw() +
  draw_grob(p_legend, x = .9, y = .5, hjust = .5, vjust = 0.5)
p_all_w_legend <- plot_grid(legend_centered, p_all, ncol = 1, rel_heights = c(0.1, 1))
p_all_w_legend


save_plot(filename = file.path(path_results, "correlations.png"),
          plot = p_all_w_legend, base_height = 8, base_aspect_ratio = 1.537)
save_plot(filename = file.path(path_results, "correlations.pdf"),
          plot = p_all_w_legend, base_height = 8, base_aspect_ratio = 1.537)
