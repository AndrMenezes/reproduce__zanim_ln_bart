rm(list = ls())
library(zanicc)
library(ggplot2)
library(cowplot)
library(parallel)
source("./utils/get_legend.R")

# Plot theme
theme_set(
  theme_cowplot(font_size = 12, font_family = "Palatino") +
    background_grid() +
    theme(text = element_text(family = "Palatino", size = 12),
          legend.position = "top")
)

# Paths
path_local <- "./pollen"
path_data <- file.path(path_local, "data")
path_results <- file.path(path_local, "results")
dir_predictions <- file.path(path_local, "03__modeling", "zanim_ln_bart",
                             "all", "predictions")


# Import data ------------------------------------------------------------------
data("pollen_data", package = "zanicc")
X_grid <- readRDS(file = file.path(path_data, "X_3d_buffer.rds"))
pollen_names <- colnames(pollen_data$Y)
d <- ncol(pollen_data$Y)
n <- nrow(pollen_data$Y)
n_grid <- nrow(X_grid)
chosen_covariates <- c("gdd5", "mtco", "aet.pet")


# Import data in wide format and join -------------------------------------
data_rs11 <- read.csv(file = file.path(path_data, "rs11_pollen.csv"))
data_rs11_climate <- read.csv(file.path(path_data, "rs11_pollen_covariates.csv"))
head(data_rs11_climate)
# Merge with the climate data
data_rs11 <- dplyr::left_join(data_rs11, data_rs11_climate, by = "sample_id",
                              relationship = "many-to-one")
rm(data_rs11_climate); gc()
data_rs11 <- dplyr::rename(data_rs11, taxa = specie)
head(data_rs11)


# Organise data for the PDPs ----------------------------------------------

NDPOST <- 5000L
if (file.path(dir_predictions, "pdp_theta.rds") && file.path(dir_predictions, "pdp_zeta.rds")) {
  data_pdp_theta <- readRDS(file = file.path(dir_predictions, "pdp_theta.rds"))
  data_pdp_zeta <- readRDS(file = file.path(dir_predictions, "pdp_zeta.rds"))
} else {
  # Load the predictions
  dtheta <- zanicc:::load_bin_predictions(fname = file.path(dir_predictions, "theta_ij.bin"),
                               n = n_grid, d = d, m = NDPOST)
  dzeta <- zanicc:::load_bin_predictions(fname = file.path(dir_predictions, "zeta_ij.bin"),
                              n = n_grid, d = d, m = NDPOST)
  # Get the unique values of each covariate for the pdp
  list_x_unique <- apply(X_grid, 2, unique)
  # Tidy the data for the PDP plot
  list_pdp_theta <- list_pdp_zeta <- list()
  for (k in seq_along(chosen_covariates)) {
    cur_x <- chosen_covariates[k]
    x_uniques <- list_x_unique[[k]]
    n_unique <- length(x_uniques)
    pdp_theta <- array(dim = c(n_unique, d, NDPOST))
    pdp_zeta <- array(dim = c(n_unique, d, NDPOST))
    for (i in seq_along(x_uniques)) {
      cat(cur_x, i, "\n")
      ids <- which(X_grid[, cur_x] == x_uniques[i])
      pdp_theta[i,,] <- apply(dtheta[ids,,], c(2, 3), mean)
      pdp_zeta[i,,] <- apply(dzeta[ids,,], c(2, 3), mean)
    }
    data_pdp_theta <- zanicc::summarise_draws_3d(pdp_theta)
    data_pdp_zeta <- zanicc::summarise_draws_3d(pdp_zeta)
    data_pdp_theta$x <- data_pdp_zeta$x <- rep(x_uniques, times = d)
    data_pdp_theta$covariate <- data_pdp_zeta$covariate <- cur_x
    data_pdp_theta$taxa <- data_pdp_zeta$taxa <- pollen_names[data_pdp_zeta$category]
    list_pdp_theta[[k]] <- data_pdp_theta
    list_pdp_zeta[[k]] <- data_pdp_zeta
  }
  data_pdp_theta <- do.call(rbind, list_pdp_theta)
  data_pdp_zeta <- do.call(rbind, list_pdp_zeta)
  # Saving data for the PDPs
  saveRDS(object = data_pdp_theta, file = file.path(dir_predictions, "pdp_theta.rds"))
  saveRDS(object = data_pdp_zeta, file = file.path(dir_predictions, "pdp_zeta.rds"))
}

# Label covariates
label_x <- c("GDD5 (°C days)", "MTCO (°C)", "AET/PET")

# PDP for all categories together for each covariate
list_plots <- list()
for (k in seq_along(chosen_covariates)) {
  cur_x <- chosen_covariates[k]
  cat(cur_x, "\n")
  data_cur <- dplyr::filter(data_pdp_theta, covariate == cur_x)
  data_cur_zeta <- dplyr::filter(data_pdp_zeta, covariate == cur_x)
  list_plots[[k]] <- ggplot(data_rs11) +
    facet_wrap(~taxa, ncol = 7) +
    geom_point(data = data_rs11, aes(x = !!sym(cur_x), y = empirical_proportion),
               alpha = 0.2, size = 0.5) +
    geom_rug(data = dplyr::filter(data_rs11, total == 0),
             aes(x = !!sym(cur_x), y = NA_real_), col = "orange") +
    geom_line(data = data_cur, aes(x = x, y = median), col = "dodgerblue") +
    geom_ribbon(data = data_cur, aes(x = x, ymin = ci_lower, ymax = ci_upper),
                fill = "dodgerblue", alpha = 0.4) +
    geom_line(data = data_cur_zeta, aes(x = x, y = median), col = "orange") +
    geom_ribbon(data = data_cur_zeta, aes(x = x, ymin = ci_lower, ymax = ci_upper),
                fill = "orange", alpha = 0.4) +
    labs(y = "Pollen composition", x = label_x[k])
  # # scale_y_continuous(
  # #   name = "Pollen composition",
  # #   sec.axis = sec_axis(~., name="Probability of structural zero")
  # # ) +
  # theme(axis.text.y.left = element_text(colour = "dodgerblue", face = "bold"),
  #       axis.text.y.right = element_text(colour = "orange", face = "bold"),
  #       axis.title.y.left = element_text(colour = "dodgerblue", face = "bold"),
  #       axis.title.y.right =  element_text(colour = "orange", face = "bold")
  # )
  save_plot(filename = file.path(path_results, paste0("pdp_effects_", cur_x, ".png")),
            plot = list_plots[[k]], base_height = 10)
  save_plot(filename = file.path(path_results, paste0("pdp_effects_", cur_x, ".pdf")),
            plot = list_plots[[k]], base_height = 10)
}

# PDPs for the following chosen taxa
chosen_taxa <- c("Picea", "Pinus.D")
list_plots <- list()
for (k in seq_along(chosen_covariates)) {
  cur_x <- chosen_covariates[k]
  data_cur <- dplyr::filter(data_pdp_theta, covariate == cur_x, taxa %in% chosen_taxa)
  data_cur_zeta <- dplyr::filter(data_pdp_zeta, covariate == cur_x, taxa %in% chosen_taxa)
  list_plots[[k]] <- ggplot(dplyr::filter(data_rs11, taxa %in% chosen_taxa)) +
    facet_wrap(~taxa, ncol = 1, scales = "free_x") +
    geom_point(data = dplyr::filter(data_rs11, taxa %in% chosen_taxa),
               aes(x = !!sym(cur_x), y = empirical_proportion),
               alpha = 0.2, size = 0.5) +
    # geom_jitter(data = dplyr::filter(data_rs11, taxa %in% chosen_taxa, total == 0),
    #             aes(x = !!sym(cur_x), y = -0.02),
    #             height = 0.015, width = 0,
    #             color = "orange", alpha = 0.2, size = 0.8) +
    geom_rug(data = dplyr::filter(data_rs11, taxa %in% chosen_taxa, total == 0),
             aes(x = !!sym(cur_x), y = NA_real_), alpha = 0.2, col = "orange") +
    geom_line(data = data_cur, aes(x = x, y = median), col = "dodgerblue") +
    geom_ribbon(data = data_cur, aes(x = x, ymin = ci_lower, ymax = ci_upper),
                fill = "dodgerblue", alpha = 0.4) +
    geom_line(data = data_cur_zeta, aes(x = x, y = median), col = "orange") +
    geom_ribbon(data = data_cur_zeta, aes(x = x, ymin = ci_lower, ymax = ci_upper),
                fill = "orange", alpha = 0.4) +
    scale_x_continuous(breaks = scales::pretty_breaks(8)) +
    labs(y = latex2exp::TeX(r'(Pollen composition)'), x = label_x[k])
}
p_all <- plot_grid(plotlist = list_plots, ncol = 3, align = "v", labels = "AUTO")
save_plot(filename = file.path(path_results, "pdps_pice_pinusd_2x3.png"),
          plot = p_all,  base_height = 7, bg = "white")
save_plot(filename = file.path(path_results, "pdps_pice_pinusd_2x3.pdf"),
          plot = p_all, base_height = 7)
