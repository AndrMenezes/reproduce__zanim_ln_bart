rm(list = ls())
library(fido)
library(zanicc)

path_local <- "./simulations/scenario_1"
path_results <- file.path(path_local, "results_sim_mln")

if (!dir.exists(path_results)) dir.create(path_results, recursive = TRUE)

compute_metrics <- function(true_values, draws,
                            div_fun = zanicc::compute_kl_simplex) {
  estimates = apply(draws, c(1, 2), mean)
  q_lo_95 <- apply(draws, c(1, 2), quantile, probs = 0.025)
  q_up_95 <- apply(draws, c(1, 2), quantile, probs = 0.975)
  q_lo_50 <- apply(draws, c(1, 2), quantile, probs = 0.25)
  q_up_50 <- apply(draws, c(1, 2), quantile, probs = 0.75)
  c(divergence = mean(div_fun(true_values, estimates)),
    coverage_95 = zanicc::compute_coverage(true_values, q_lo_95, q_up_95))
}

# Simulate data ----------------------------------------------------------------
n_replica <- 50L
n_sample <- 400L
d <- 4L

if (file.exists(file.path(path_results, "data.rds"))) {
  list_data <- readRDS(file = file.path(path_results, "data.rds"))
} else {
  set.seed(1212)
  n_trials <- sample(seq.int(100L, 500L), n_sample, replace = TRUE)
  X <- as.matrix(seq(-1, 1, length.out = n_sample))
  eta_theta <- cbind(5*cos(pi*X), 1.5*sin(2*pi*X), 2*(X^3), -2*(X^2))
  alphas <- exp(eta_theta)
  # Generate covariance matrix
  q_factors <- 2L
  Gamma <- matrix(data = stats::runif(d * q_factors, 0, 1), nrow = d, ncol = q_factors)
  Psi <- diag(x = seq(0.32, 0.35, length.out = d), nrow = d, ncol = d)
  true_Sigma_U <- tcrossprod(Gamma) + Psi
  chol_Sigma_U <- chol(true_Sigma_U)
  U <- matrix(nrow = n_sample, ncol = d)
  for (i in seq_len(n_sample)) U[i, ] <- drop(stats::rnorm(n = d) %*% chol_Sigma_U)

  list_data <- vector(mode = "list", length = n_replica)
  for (r in seq_len(n_replica)) {
    Y <- true_thetas <- true_varthetas <- matrix(nrow = n_sample, ncol = d)
    for (i in seq_len(n_sample)) {
      p_ij <- alphas[i, ] / sum(alphas[i, ])
      true_thetas[i, ] <- p_ij
      true_varthetas[i, ] <- alphas[i, ] * exp(U[i, ]) / sum(alphas[i, ] * exp(U[i, ]))
      Y[i, ] <- stats::rmultinom(n = 1L, size = n_trials[i],
                                 prob = true_varthetas[i, ])
    }
    list_data[[r]] <- list(Y = Y, X = X, true_thetas = true_thetas,
                           true_varthetas = true_varthetas)
  }
  saveRDS(object = list_data, file = file.path(path_results, "data.rds"))
}

# MCMC and model settings  -----------------------------------------------------

NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L

# Fitting the models -----------------------------------------------------------

list_tab <- vector(mode = "list", length = n_replica)
list_draws_zanim_ln_bart <- vector(mode = "list", length = n_replica)
for (r in seq_len(n_replica)) {

  cat(r, "of", n_replica, "\n")

  # Select data
  Y <- list_data[[r]]$Y
  X <- list_data[[r]]$X
  true_thetas <- list_data[[r]]$true_thetas
  true_varthetas <- list_data[[r]]$true_varthetas
  is_zero <- list_data[[r]]$Y == 0L
  true_structural <- matrix(0L, nrow = n_sample, ncol = d)

  # Add intercept
  Xwint <- cbind(1, X)

  # ZANIM-BART
  zanim_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)

  # ZANIM-LN-BART
  zanim_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "zanim_ln_bart",
                          ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                          ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE,
                          covariance_type = "fa_mgp")

  # ML-BART
  mult_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "ml_bart",
                      ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                      keep_draws = TRUE)

  # MLN-BART
  mult_ln_bart <- zanicc(Y = Y, X_count = X, X_zi = X, model = "mln_bart",
                         ntrees_theta = NTREES_THETA, ndpost = NDPOST, nskip = NSKIP,
                         keep_draws = TRUE, covariance_type = "fa_mgp")

  # ZANIDM-regression
  zanidm_reg <- zanicc(Y = Y, X_count = Xwint, X_zi = Xwint, model = "zanidm_reg",
                       ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)

  # DM-regression
  dm_reg <- zanicc(Y = Y, X_count = Xwint, model = "dm_reg", ndpost = NDPOST,
                   nskip = NSKIP, keep_draws = TRUE)

  # ZANIDM splines
  Xbs <- splines::bs(X, df = 6, intercept = TRUE)
  zanidm_sp <- zanicc(Y = Y, X_count = Xbs, X_zi = Xbs, model = "zanidm_reg",
                      ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)

  # ZANIM splines
  zanim_sp <- zanicc(Y = Y, X_count = Xbs, X_zi = Xbs, model = "zanim_reg",
                     ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)

  # ZANIM-LN splines
  zanim_ln_sp <- zanicc(Y = Y, X_count = Xbs, X_zi = Xbs, model = "zanim_ln_reg",
                        ndpost = NDPOST, nskip = NSKIP, keep_draws = TRUE)

  # Multinomial-LN-GP
  d <- ncol(Y)
  n <- nrow(Y)
  ini <- proc.time()
  fit <- fido::basset(t(Y), t(X), Theta = function(X) matrix(0, d - 1, n),
                      Gamma = function(X) fido::SE(X, sigma = 1),
                      n_samples = NDPOST)
  elapsed_time_gp <- proc.time() - ini
  fit_p <- fido::to_proportions(fit)
  draws_theta_gp <- aperm(fit_p$Lambda, c(2, 1, 3))
  draws_abundance_gp <- aperm(fit_p$Eta, c(2, 1, 3))

  # List with draws by model
  list_draws_theta <- list(zanim_bart = zanim_bart$draws_theta,
                           zanim_ln_bart = zanim_ln_bart$draws_theta,
                           mult_bart = mult_bart$draws_theta,
                           mult_ln_bart = mult_ln_bart$draws_theta,
                           zanidm_reg = zanidm_reg$draws_theta,
                           zanidm_sp = zanidm_sp$draws_theta,
                           zanim_sp = zanim_sp$draws_theta,
                           zanim_ln_sp = zanim_ln_sp$draws_theta,
                           dm_reg = dm_reg$draws_theta,
                           mult_ln_gp = draws_theta_gp)

  list_draws_vartheta <- list(
    zanim_bart = zanim_bart$draws_abundance,
    zanim_ln_bart = zanim_ln_bart$draws_abundance,
    mult_bart = mult_bart$draws_theta,
    mult_ln_bart = mult_ln_bart$draws_abundance,
    zanidm_reg = zanidm_reg$draws_abundance,
    zanidm_sp = zanidm_sp$draws_abundance,
    zanim_sp = zanim_sp$draws_abundance,
    zanim_ln_sp = zanim_ln_sp$draws_abundance,
    dm_reg = dm_reg$draws_abundance,
    mult_ln_gp = draws_abundance_gp
  )

  list_draws_zeta <- list(
    zanim_bart = zanim_bart$draws_zeta,
    zanim_ln_bart = zanim_ln_bart$draws_zeta,
    zanidm_reg = zanidm_reg$draws_zeta,
    zanidm_sp = zanidm_sp$draws_zeta,
    zanim_sp = zanim_sp$draws_zeta,
    zanim_ln_sp = zanim_ln_sp$draws_zeta)

  theta <- lapply(list_draws_theta,
                  function(draws)
                    compute_metrics(true_values = true_thetas,
                                    draws = draws,
                                    div_fun = zanicc::compute_kl_simplex))
  theta <- dplyr::bind_rows(theta, .id = "model")

  vartheta <- lapply(list_draws_vartheta,
                     function(draws)
                       compute_metrics(true_values = true_varthetas,
                                       draws = draws,
                                       div_fun = zanicc::compute_js))
  vartheta <- dplyr::bind_rows(vartheta, .id = "model")


  structural_zeros <- lapply(list_draws_vartheta[c("zanim_bart", "zanim_ln_bart",
                                                   "zanidm_reg", "zanidm_sp",
                                                   "zanim_sp", "zanim_ln_sp")],
                             function(draws) {
                               by_category <- lapply(seq_len(d), function(j) {
                                 per_draw <- lapply(seq_len(dim(draws)[3L]), function(k) {
                                   compute_classification_metrics(
                                     truth = true_structural[is_zero[, j], j],
                                     estimated = as.integer(draws[is_zero[, j], j, k] == 0))
                                 })
                                 colMeans(do.call(rbind, per_draw))
                               })
                               # Taking the average over categories
                               colMeans(do.call(rbind, by_category))
                             })
  structural_zeros <- dplyr::bind_rows(structural_zeros, .id = "model")

  colnames(vartheta) <- c("model", "js_vartheta", "coverage_95_vartheta")
  colnames(theta) <- c("model", "kl_theta", "coverage_95_theta")


  tab <- dplyr::left_join(theta, vartheta, by = "model") |>
    dplyr::left_join(structural_zeros, by = "model")

  tab$time <- c(zanim_bart$elapsed_time[3], zanim_ln_bart$elapsed_time[3],
                mult_bart$elapsed_time[3], mult_ln_bart$elapsed_time[3],
                zanidm_reg$elapsed_time[3], zanidm_sp$elapsed_time[3],
                zanim_sp$elapsed_time[3], zanim_ln_sp$elapsed_time[3],
                dm_reg$elapsed_time[3], elapsed_time_gp[3])
  tab$replica <- r
  list_tab[[r]] <- tab
}
saveRDS(object = list_tab, file = file.path(path_results, "list_tab.rds"))
saveRDS(object = list_draws_zanim_ln_bart, file = file.path(path_results, "list_draws_zanim_ln_bart.rds"))

tabs <- do.call(rbind, list_tab)
tabs |>
  dplyr::group_by(model) |>
  dplyr::summarise(dplyr::across(kl_theta:time, mean))
