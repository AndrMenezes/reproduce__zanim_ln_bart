rm(list = ls());gc()
library(zanicc)
library(ggplot2)
library(cowplot)
theme_set(
  theme_cowplot(font_size = 16, font_family = "Palatino") +
    background_grid()
)

dir_local <- "./simulations/11__scenario_3"
dir_data <- file.path(dir_local, "data")
dir_results <- file.path(dir_local, "results")

# Scenario
d <- 10L
p <- 100L
dgp <- "zanidm"
r <- 1L
n <- 1000L

# Hyperparameters
NTREES_THETA <- NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L

# Import data
fdat <- sprintf("sim_data_%s__n=%i_d=%i_p=%i_r=%i.rds", dgp, n, d, p, r)
list_data <- readRDS(file = file.path(dir_data, fdat))

Y <- list_data$Y
X <- list_data$X
covariates_counts <- list_data$covariates_counts
covariates_zi <- list_data$covariates_zi
true_vartheta <- list_data$true_varthetas
true_theta <- list_data$true_varthetas
true_zeta <- list_data$true_zetas
colMeans(Y == 0)
colMeans(1L - list_data$Z)


# Run models -------------------------------------------------------------------

zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                     ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                     ndpost = NDPOST, nskip = NSKIP, sparse = rep(FALSE, 2L))

zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                        ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                        ndpost = NDPOST, nskip = NSKIP, sparse = rep(FALSE, 2L),
                        covariance_type = "fa_mgp")

zanim_ln_bart2020 <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                        ntrees_theta = 20, ntrees_zeta = 20,
                        ndpost = NDPOST, nskip = NSKIP, sparse = rep(FALSE, 2L),
                        covariance_type = "fa_mgp")

zanim_dart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                     ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                     ndpost = NDPOST, nskip = NSKIP, sparse = rep(TRUE, 2L))

zanim_ln_dart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                        ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                        ndpost = NDPOST, nskip = NSKIP, sparse = rep(TRUE, 2L),
                        covariance_type = "fa_mgp")

save_model(object = zanim_bart, model_dir = dir_results_obj,
           file_name = "zanim_bart.rds")
save_model(object = zanim_ln_bart, model_dir = dir_results_obj,
           file_name = "zanim_ln_bart.rds")
save_model(object = zanim_dart, model_dir = dir_results_obj,
           file_name = "zanim_dart.rds")
save_model(object = zanim_ln_dart, model_dir = dir_results_obj,
           file_name = "zanim_ln_dart.rds")

zanim_bart <- load_model(model_dir = dir_results_obj, file_name = "zanim_bart.rds")
zanim_dart <- load_model(model_dir = dir_results_obj, file_name = "zanim_dart.rds")
zanim_ln_bart <- load_model(model_dir = dir_results_obj, file_name = "zanim_ln_bart.rds")
zanim_ln_dart <- load_model(model_dir = dir_results_obj, file_name = "zanim_ln_dart.rds")


c(zanim_ln_bart=zanicc::compute_js(true_vartheta,
                     apply(zanim_ln_bart$draws_abundance, c(1, 2), mean)),
  zanim_ln_dart=zanicc::compute_js(true_vartheta,
                     apply(zanim_ln_dart$draws_abundance, c(1, 2), mean)))

c(zanim_ln_bart=zanicc::compute_kl_simplex(true_theta,
                     apply(zanim_ln_bart$draws_theta, c(1, 2), mean)),
  zanim_ln_dart=zanicc::compute_kl_simplex(true_theta,
                     apply(zanim_ln_dart$draws_theta, c(1, 2), mean)))

c(zanim_ln_bart=zanicc::compute_js(true_zeta,
                     apply(zanim_ln_bart$draws_zeta, c(1, 2), mean)),
  zanim_ln_dart=zanicc::compute_js(true_zeta,
                     apply(zanim_ln_dart$draws_zeta, c(1, 2), mean)))

js_zanim_bart <- zanicc::compute_js(true_vartheta,
                                    apply(zanim_bart$draws_abundance, c(1, 2), mean))
js_zanim_ln_bart <- zanicc::compute_js(true_vartheta,
                                       apply(zanim_ln_bart$draws_abundance, c(1, 2), mean))


# Plot ------------------------------------------------------------------------
p <- ncol(X)
d <- ncol(Y)
data_vs_count_zanim_ln_bart <- data.frame(prob = c(zanim_ln_bart$mppi_theta),
                                       covariate = rep(1:p, times = d),
                                       included = c(covariates_counts),
                                       category = rep(1:d, each = p),
                                       model = "ZANIM-LN-BART")
data_vs_count_zanim_ln_bart2020 <- data.frame(prob = c(zanim_ln_bart2020$mppi_theta),
                                       covariate = rep(1:p, times = d),
                                       included = c(covariates_counts),
                                       category = rep(1:d, each = p),
                                       model = "ZANIM-LN-BART")
data_vs_count_zanim_ln_dart <- data.frame(prob = c(zanim_ln_dart$mppi_theta),
                                          covariate = rep(1:p, times = d),
                                          included = c(covariates_counts),
                                          category = rep(1:d, each = p),
                                          model = "ZANIM-LN-DART")

data_vs_count <- rbind(data_vs_count_zanim_ln_bart, data_vs_count_zanim_ln_dart)
data_vs_count$model <- forcats::fct_relevel(data_vs_count$model, "ZANIM-LN-DART")

p_vs_count <- ggplot(data_vs_count, aes(x = covariate, y = prob, col = model)) +
  facet_grid(model~category) +
  geom_point(data = dplyr::filter(data_vs_count, included == 1L),
             shape = 4, size = 4, col = "blue") +
  geom_point() +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  colorspace::scale_color_discrete_qualitative() +
  scale_x_continuous(breaks = scales::pretty_breaks(8), limits = c(1, p)) +
  scale_y_continuous(breaks = scales::pretty_breaks(6), limits = c(0, 1)) +
  labs(x = "Covariate k", y = "Prob[k in model]", col = "") +
  ggtitle("Probability of inclusion f_j^{(c)}")
p_vs_count

data_vs_count_zanim_ln_bart$category <- sprintf("j == %i", data_vs_count_zanim_ln_bart$category)
data_vs_count_zanim_ln_bart$category <- forcats::fct_relevel(data_vs_count_zanim_ln_bart$category,
                                                             sprintf("j == %i", 1:10))
data_vs_count_zanim_ln_bart2020$category <- sprintf("j == %i", data_vs_count_zanim_ln_bart2020$category)
data_vs_count_zanim_ln_bart2020$category <- forcats::fct_relevel(data_vs_count_zanim_ln_bart2020$category,
                                                             sprintf("j == %i", 1:10))
data_vs_count_zanim_ln_dart$category <- sprintf("j == %i", data_vs_count_zanim_ln_dart$category)
data_vs_count_zanim_ln_dart$category <- forcats::fct_relevel(data_vs_count_zanim_ln_dart$category,
                                                             sprintf("j == %i", 1:10))

p_mppi_zanim_ln_bart <- ggplot(data_vs_count_zanim_ln_bart,
                               aes(x = covariate, y = prob)) +
  facet_wrap(~category, labeller = label_parsed, nrow = 2) +
  geom_point(size = 1) +
  geom_point(data = dplyr::filter(data_vs_count_zanim_ln_bart, included == 1L),
             shape = 19, size = 2, col = "red") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = c(1, seq(20, 100, by = 20)), limits = c(1, p)) +
  scale_y_continuous(breaks = scales::pretty_breaks(6), limits = c(0, 1)) +
  labs(x = "Covariate index", y = "MPPI")

p_mppi_zanim_ln_bart2020 <- ggplot(data_vs_count_zanim_ln_bart2020,
                               aes(x = covariate, y = prob)) +
  facet_wrap(~category, labeller = label_parsed, nrow = 2) +
  geom_point(size = 1) +
  geom_point(data = dplyr::filter(data_vs_count_zanim_ln_bart2020, included == 1L),
             shape = 19, size = 2, col = "red") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = c(1, seq(20, 100, by = 20)), limits = c(1, p)) +
  scale_y_continuous(breaks = scales::pretty_breaks(6), limits = c(0, 1)) +
  labs(x = "Covariate index", y = "MPPI")

p_mppi_zanim_ln_dart <- ggplot(data_vs_count_zanim_ln_dart,
                               aes(x = covariate, y = prob)) +
  facet_wrap(~category, labeller = label_parsed, nrow = 2) +
  geom_point(size = 1) +
  geom_point(data = dplyr::filter(data_vs_count_zanim_ln_dart, included == 1L),
             shape = 19, size = 2, col = "red") +
  geom_hline(yintercept = 0.5, linetype = "dashed") +
  scale_x_continuous(breaks = c(1, seq(20, 100, by = 20)), limits = c(1, p)) +
  scale_y_continuous(breaks = scales::pretty_breaks(6), limits = c(0, 1)) +
  labs(x = "Covariate index", y = "MPPI")

p_grid <- cowplot::plot_grid(p_mppi_zanim_ln_dart,
                             p_mppi_zanim_ln_bart,
                             p_mppi_zanim_ln_bart2020,
                             align = "hv", labels = "AUTO", ncol = 1)
save_plot(filename = file.path(dir_results, "example_mppi.pdf"), plot = p_grid,
          base_height = 10)
