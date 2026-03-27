rm(list = ls());gc()
library(fido)
library(zanicc)
library(ggplot2)
library(cowplot)

path_local <- "./simulations/scenario_1"
path_results <- file.path(path_local, "results_sim_zanim_ln")

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

# Plot theme
theme_set(
  theme_cowplot(font_size = 16) +
    background_grid() +
    theme(text = element_text(size = 16), legend.position = "top")
)

compute_metrics <- function(true_values, draws, kl_fun = zanicc::compute_kl_simplex) {
  estimates = apply(draws, c(1, 2), mean)
  q_lo_95 <- apply(draws, c(1, 2), quantile, probs = 0.025)
  q_up_95 <- apply(draws, c(1, 2), quantile, probs = 0.975)
  q_lo_50 <- apply(draws, c(1, 2), quantile, probs = 0.25)
  q_up_50 <- apply(draws, c(1, 2), quantile, probs = 0.75)
  c(kl = mean(kl_fun(true_values, estimates)),
    frob = zanicc::compute_frob(true_values, estimates),
    abs_diff = zanicc::compute_abs_diff(true_values, estimates),
    coverage_95 = zanicc::compute_coverage(true_values, q_lo_95, q_up_95),
    coverage_50 = zanicc::compute_coverage(true_values,  q_lo_50, q_up_50))
}

# Simulate data ----------------------------------------------------------------
d <- 4L
n_sample <- 400L

if (file.exists(file.path(path_results, "data.rds"))) {
  list_data <- readRDS(file = file.path(path_results, "data.rds"))
  Y <- list_data$Y
  X <- list_data$X
  Z <- list_data$Z
  true_thetas <- list_data$true_thetas
  true_zetas <- list_data$true_zetas
  true_varthetas <- list_data$true_varthetas
} else {
  set.seed(1212)
  n_trials <- sample(seq.int(100L, 500L), n_sample, replace = TRUE)
  X <- as.matrix(seq(-1, 1, length.out = n_sample))
  eta_theta <- cbind(5*cos(pi*X), 1.5*sin(2*pi*X), 2*(X^3), -2*(X^2))
  eta_zeta <- matrix(nrow = n_sample, ncol = d)
  intercept <- rep(1.5, d) # seq(1.5, 2.5, length.out = d)
  eta_zeta <- cbind(exp(-5.0 * X^2), X - 2*(X - 0.5)^2, -2*X + 3 * X^3, 3*X - 2 * X^3)
  eta_zeta <- t(t(eta_zeta) - intercept)
  true_zetas <- stats::pnorm(eta_zeta)
  alphas <- exp(eta_theta)
  # Generate covariance matrix
  q_factors <- 2L
  Gamma <- matrix(data = stats::runif(d * q_factors, 0, 1), nrow = d, ncol = q_factors)
  Psi <- diag(x = seq(0.32, 0.35, length.out = d), nrow = d, ncol = d)
  true_Sigma_U <- tcrossprod(Gamma) + Psi
  chol_Sigma_U <- chol(true_Sigma_U)
  U <- matrix(nrow = n_sample, ncol = d)
  for (i in seq_len(n_sample)) {
    z <- stats::rnorm(n = d)
    U[i, ] <- drop(z %*% chol_Sigma_U)
  }
  Y <- Z <- true_thetas <- true_varthetas <- matrix(nrow = n_sample, ncol = d)
  for (i in seq_len(n_sample)) {
    z <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])
    is_zero <- z == 0L
    # Hack to avoid all zeros (it happen very rarely)
    while (all(is_zero)) {
      z <- stats::rbinom(n = d, size = 1L, prob = 1.0 - true_zetas[i, ])
      is_zero <- z == 0L
    }
    p_ij <- alphas[i, ] / sum(alphas[i, ])
    true_thetas[i, ] <- p_ij
    true_varthetas[i, ] <- z * alphas[i, ] * exp(U[i, ]) / sum(z * alphas[i, ] * exp(U[i, ]))
    # if (all(is_zero)) {Y[i, ] <- rep(0L, d); true_varthetas[i, ] <- 0.0}
    if (sum(is_zero) == d - 1L) {
      Y[i, ] <- rep(0L, d)
      Y[i, !is_zero] <- n_trials[i]
    } else {
      Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i], prob = true_varthetas[i, ])
    }
    Z[i, ] <- z
  }
  list_data <- list(Y = Y, X = X, Z = Z, true_thetas = true_thetas,
                    true_zetas = true_zetas, true_varthetas = true_varthetas)
  saveRDS(object = list_data, file = file.path(path_results, "data.rds"))
}

# Organise data frame
data_sim <- data.frame(id = rep(seq_len(n_sample), each = d),
                       category = rep(seq_len(d), times = n_sample),
                       x = rep(X[, 1L], each = d),
                       theta = c(t(true_thetas)),
                       vartheta = c(t(true_varthetas)),
                       zeta = c(t(true_zetas)),
                       total = c(t(Y)), z = c(t(Z)),
                       prop = c(apply(Y, 1L, function(z) z/sum(z))))
data_sim$category_lab <- paste0("j == ", data_sim$category)
ggplot(data_sim, aes(x = x, y = theta)) + facet_wrap(~category) + geom_line()
ggplot(data_sim, aes(x = x, y = vartheta)) + facet_wrap(~category) + geom_line()
ggplot(data_sim, aes(x = x, y = zeta)) + facet_wrap(~category) + geom_line()
any(rowSums(Y) == 0)
table(rowSums(Y) == 0)
cbind(all_zeros = colMeans(Y == 0), structural_zeros = colMeans(1 - Z)
      , sampling_zeros = colMeans(Y == 0) - colMeans(1 - Z))
ggplot(data_sim, aes(x = x, y = prop)) + facet_wrap(~category) +
  geom_point() + geom_line(aes(y = theta)) +
  geom_point(data = data_sim[data_sim$total == 0, ], aes(col = z == 0))
tab_zeros <- cbind(all_zeros = colMeans(Y == 0), structural_zeros = colMeans(1 - Z)
                   , sampling_zeros = colMeans(Y == 0) - colMeans(1 - Z))
tab_zeros

# Fitting the models -----------------------------------------------------------

NTREES_THETA <- 200L
NTREES_ZETA <- 200L
NDPOST <- 5000L
NSKIP <- 10000L

# ZANIM-BART
f_zanim_bart <- file.path(path_results, "zanim_bart.rds")
if (file.exists(f_zanim_bart)) {
  zanim_bart <- readRDS(f_zanim_bart)
} else {
  zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)
  saveRDS(object = zanim_bart, file = f_zanim_bart)
}

# ZANIM-LN-BART
f_zanim_ln_bart <- file.path(path_results, "zanim_ln_bart.rds")
if (file.exists(f_zanim_ln_bart)) {
  zanim_ln_bart <- readRDS(f_zanim_ln_bart)
} else {
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          covariance_type = "fa_mgp")
  saveRDS(object = zanim_ln_bart, file = f_zanim_ln_bart)
}

# Multinomial logistic BART
f_mult_bart <- file.path(path_results, "mult_bart.rds")
if (file.exists(f_mult_bart)) {
  mult_bart <- readRDS(f_mult_bart)
} else {
  mult_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "mult_bart",
                      ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                      keep_draws = TRUE)
  saveRDS(object = mult_bart, file = f_mult_bart)
}

# Multinomial logistic normal BART
f_mult_ln_bart <- file.path(path_results, "mult_ln_bart.rds")
if (file.exists(f_mult_ln_bart)) {
  mult_ln_bart <- readRDS(f_mult_ln_bart)
} else {
  mult_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "mult_ln_bart",
                         ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                         keep_draws = TRUE, covariance_type = "fa_mgp")
  saveRDS(object = mult_ln_bart, file = f_mult_ln_bart)
}

# Regression models
Xwint <- cbind(1, X)

# ZANIDM-regression
f_zanidm_reg <- file.path(path_results, "zanidm_reg.rds")
if (file.exists(f_zanidm_reg)) {
  zanidm_reg <- readRDS(f_zanidm_reg)
} else {
  zanidm_reg <- zanicc(Y = Y, X_count = Xwint, X_zi = Xwint, model = "zanidm_reg",
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)
  saveRDS(object = zanidm_reg, file = f_zanidm_reg)
}

# DM-regression
f_dm_reg <- file.path(path_results, "dm_reg.rds")
if (file.exists(f_dm_reg)) {
  dm_reg <- readRDS(f_dm_reg)
} else {
  dm_reg <- zanicc(Y = Y, X_count = Xwint, model = "dm_reg", ndpost = NDPOST,
                   nskip = NSKIP, keep_draws = TRUE)
  saveRDS(object = dm_reg, file = f_dm_reg)
}

# Multinomial-GP
d <- ncol(Y)
n <- nrow(Y)
ini <- proc.time()
fit <- fido::basset(t(Y), t(X), Theta = function(X) matrix(0, d - 1, n),
                    Gamma = function(X) fido::SE(X, sigma = 1),
                    n_samples = NDPOST)
elapsed_time_gp <- proc.time() - ini
fit_p <- fido::to_proportions(fit)
draws_theta_gp = aperm(fit_p$Lambda, c(2, 1, 3))
draws_abundance_gp = aperm(fit_p$Eta, c(2, 1, 3))



# Create table with aggregate results ------------------------------------------

list_draws <- list(zanim_bart = zanim_bart$draws_theta,
                   zanim_ln_bart = zanim_ln_bart$draws_theta,
                   mult_bart = mult_bart$draws_theta,
                   mult_ln_bart = mult_ln_bart$draws_theta,
                   zanidm_reg = zanidm_reg$draws_theta,
                   dm_reg = dm_reg$draws_theta,
                   mult_ln_gp = draws_theta_gp)
res_theta <- lapply(list_draws, function(x) {
  compute_metrics(true_thetas, x)
})
res_theta <- dplyr::bind_rows(res_theta, .id = "model")

list_draws <- list(zanim_bart = zanim_bart$draws_abundance,
                   zanim_ln_bart = zanim_ln_bart$draws_abundance,
                   mult_bart = mult_bart$draws_theta,
                   mult_ln_bart = mult_ln_bart$draws_abundance,
                   zanidm_reg = zanidm_reg$draws_abundance,
                   dm_reg = dm_reg$draws_abundance,
                   mult_ln_gp = draws_abundance_gp)
res_vartheta <- lapply(list_draws, function(x) {
  compute_metrics(true_varthetas, x)
})
ess_vartheta <- lapply(list_draws, function(x) {
  coda::effectiveSize(coda::as.mcmc(compute_frob_chain(true_varthetas, x)))
})
ess_vartheta <- dplyr::bind_rows(ess_vartheta, .id = "model")
res_vartheta <- dplyr::bind_rows(res_vartheta, .id = "model")

list_draws <- list(zanim_bart = zanim_bart$draws_zeta,
                   zanim_ln_bart = zanim_ln_bart$draws_zeta,
                   zanidm_reg = zanidm_reg$draws_zeta)
res_zeta <- lapply(list_draws, function(x) {
  compute_metrics(true_zetas, x, kl_fun = zanicc::compute_kl_prob)
})
res_zeta <- dplyr::bind_rows(res_zeta, .id = "model")

# Table
tab <- dplyr::left_join(
  dplyr::rename(res_theta[, c("model", "kl", "coverage_95")],
                kl_theta = kl, coverage_95_theta = coverage_95),
  dplyr::rename(res_vartheta[, c("model", "frob", "kl", "coverage_95")],
                kl_vartheta = kl,
                frob_vartheta = frob,
                coverage_95_vartheta = coverage_95),
  by = "model"
)
tab <- dplyr::left_join(tab,
                        dplyr::rename(res_zeta[, c("model", "kl", "coverage_95")],
                                      kl_zeta = kl, coverage_95_zeta = coverage_95),
                        by = "model")
tab <- dplyr::left_join(tab, dplyr::rename(ess_vartheta, ess = var1),
                        by = "model")
tab$time <- c(zanim_bart$elapsed_time[3],
              zanim_ln_bart$elapsed_time[3],
              mult_bart$elapsed_time[3],
              mult_ln_bart$elapsed_time[3],
              zanidm_reg$elapsed_time[3], dm_reg$elapsed_time[3],
              elapsed_time_gp[3])
tab
saveRDS(object = tab, file = file.path(path_results, "table_summary.rds"))


# Plot compositional probabilities ---------------------------------------------

COLORS <- c(colorspace::qualitative_hcl(3, palette = "Dark 3"), "#9467BD")

data_theta_zanim_bart <- zanicc::summarise_draws_3d(x = zanim_bart$draws_theta)
data_theta_zanim_ln_bart <- zanicc::summarise_draws_3d(x = zanim_ln_bart$draws_theta)
data_theta_mult_bart <- zanicc::summarise_draws_3d(x = mult_bart$draws_theta)
data_theta_mult_ln_bart <- zanicc::summarise_draws_3d(x = mult_ln_bart$draws_theta)
data_theta_zanidm <- zanicc::summarise_draws_3d(x = zanidm_reg$draws_theta)
data_theta_mult_gp <- zanicc::summarise_draws_3d(x = draws_theta_gp)
data_theta_zanim_ln_bart$x <- data_theta_mult_ln_bart$x <- data_theta_mult_bart$x <- data_theta_mult_gp$x <- data_theta_zanim_bart$x <- data_theta_zanidm$x <- rep(c(X), times = d)

data_theta <- dplyr::bind_rows(
  dplyr::mutate(data_theta_zanim_ln_bart, model = "ZANIM-LN-BART"),
  dplyr::mutate(data_theta_mult_ln_bart, model = "MLN-BART"),
  dplyr::mutate(data_theta_mult_gp, model = "MLN-GP")
  , dplyr::mutate(data_theta_zanidm, model = "ZANIDM-reg")
)

data_theta$category_lab <- paste0("j == ", data_theta$category)
data_theta$model <- forcats::fct_relevel(data_theta$model, "ZANIM-LN-BART", "MLN-BART", "MLN-GP")

p_theta <- ggplot(data = data_sim) +
  geom_line(mapping = aes(x = x, y = theta, col = "Truth", fill = "Truth"), linewidth = 0.8) +
  facet_wrap(~category_lab, labeller = label_parsed) +
  geom_rug(data = dplyr::filter(data_sim, total == 0L),
           mapping = aes(y = NA_real_, x = x)) +
  geom_line(data = data_theta, mapping = aes(x = x, y = median, col = model)) +
  geom_ribbon(data = data_theta,
              aes(x = x, ymin = ci_lower, ymax = ci_upper, fill = model),
              alpha = 0.3) +
  labs(y = latex2exp::TeX(r'(Count probabilities, $\theta_{ij}$)'),
       x = expression(x[i]), col = "", fill = "") +
  scale_color_manual(breaks = c("Truth",
                                "ZANIM-LN-BART",
                                "MLN-BART", "MLN-GP",
                                "ZANIDM-reg"),
                     values = c("Truth" = "black",
                                "ZANIM-LN-BART" = COLORS[3L],
                                "MLN-BART" = COLORS[1L],
                                "MLN-GP" = COLORS[4L],
                                "ZANIDM-reg" = COLORS[2L]
                     )) +
  scale_fill_manual(breaks = c("Truth", "ZANIM-LN-BART", "MLN-BART", "MLN-GP",
                               "ZANIDM-reg"),
                    values = c(
                      "Truth" = "black",
                      "ZANIM-LN-BART" = COLORS[3L],
                      "MLN-BART" = COLORS[1L],
                      "MLN-GP" = COLORS[4L],
                      "ZANIDM-reg" = COLORS[2L]
                    ))
p_theta
save_plot(filename = file.path(path_results, "theta_scenario_1_zanim_ln.pdf"),
          plot = p_theta, base_aspect_ratio = 1.537, base_height = 8)

# Plot structural zero probabilities -------------------------------------------

data_zeta_zanim_ln_bart <- zanicc::summarise_draws_3d(x = zanim_ln_bart$draws_zeta)
data_zeta_zanidm <- zanicc::summarise_draws_3d(x = zanidm_reg$draws_zeta)
data_zeta_zanidm$x <- data_zeta_zanim_ln_bart$x <- rep(c(X), times = d)

data_zeta <- dplyr::bind_rows(
  dplyr::mutate(data_zeta_zanim_ln_bart, model = "ZANIM-LN-BART"),
  dplyr::mutate(data_zeta_zanidm, model = "ZANIDM-reg"))
data_zeta$category_lab <- paste0("j == ", data_zeta$category)
data_zeta$model <- forcats::fct_relevel(data_zeta$model, "ZANIM--LN-BART")

p_zeta <- ggplot(data = data_sim) +
  geom_line(mapping = aes(x = x, y = zeta, col = "Truth", fill = "Truth"), linewidth = 0.8) +
  facet_wrap(~category_lab, labeller = label_parsed) +
  geom_rug(data = dplyr::filter(data_sim, total == 0L),
           mapping = aes(y = NA_real_, x = x)) +
  geom_line(data = data_zeta, mapping = aes(x = x, y = median, col = model)) +
  geom_ribbon(data = data_zeta, aes(x = x, ymin = ci_lower, ymax = ci_upper,
                                    fill = model), alpha = 0.3) +
  labs(y = latex2exp::TeX(r'(Structural zero probabilities, $\zeta_{ij}$)'),
       x = expression(x[i]), col = "", fill = "") +
  scale_color_manual(breaks = c("Truth", "ZANIM-LN-BART", "ZANIDM-reg"),
                     values = c("Truth" = "black",
                                "ZANIM-LN-BART" = COLORS[3L],
                                "ZANIDM-reg" = COLORS[2L]
                                )) +
  scale_fill_manual(breaks = c("Truth", "ZANIM-LN-BART", "ZANIDM-reg"),
                    values = c("Truth" = "black",
                               "ZANIM-LN-BART" = COLORS[3L],
                               "ZANIDM-reg" = COLORS[2L]))
p_zeta
save_plot(filename = file.path(path_results, "zeta_scenario_1_zanim_ln.pdf"),
          plot = p_zeta, base_aspect_ratio = 1.537,
          base_height = 8)
