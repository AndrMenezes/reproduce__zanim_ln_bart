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

# Default hyper-parameters
.hyper <- list(model = "mult_bart", ndpost = 1000L, nskip = 1000L,
               ntrees_theta = 20L, ntrees_zeta = 20L, covariance_type = "fa_mgp")

#' Wrapper function to run models and compute statistics of predictions against the
#' true values.
run_models <- function(Y, X, hyper = .hyper,
                       true_thetas, true_varthetas, true_zetas,
                       save_mod = FALSE, path_save = NULL,
                       fname = paste0("mod_", hyper$model, ".rds")) {

  model <- match.arg(hyper$model, c("mult_bart", "mult_ln_bart",
                                    "zanim_bart", "zanim_ln_bart",
                                    "zanim_reg", "zanidm_reg",
                                    "dm_reg", "mult_gp_sq_exp"))
  # Add intercept for regression models
  if (model %in% c("zanim_reg", "zanidm_reg", "dm_reg")) X <- cbind(1, X)


  if (model == "mult_gp_sq_exp") {
    d <- ncol(Y)
    n <- nrow(Y)
    ini <- proc.time()
    fit <- fido::basset(t(Y), t(X), Theta = function(X) matrix(0, d - 1, n),
                        Gamma = function(X) fido::SE(X, sigma = 1),
                        n_samples = hyper$ndpost)
    elapse <- proc.time() - ini
    fit_p <- fido::to_proportions(fit)
    mod <- list(draws_theta = aperm(fit_p$Lambda, c(2, 1, 3)),
                draws_abundance = aperm(fit_p$Eta, c(2, 1, 3)),
                elapsed_time = elapse)
    rm(fit); gc()
  } else {
    mod <- zanicc(Y = Y, X_count = X, X_zi = X, model = model,
                  ntrees_theta = hyper$ntrees_theta,
                  ntrees_zeta = hyper$ntrees_zeta, ndpost = hyper$ndpost,
                  nskip = hyper$nskip, keep_draws = TRUE, save_trees = FALSE,
                  covariance_type = hyper$covariance_type)
  }
  # ESS of FROB
  ess <- unname(coda::effectiveSize(
    coda::as.mcmc(zanicc::compute_frob_chain(true_values = true_thetas,
                                             draws = mod$draws_theta))))
  sec <- unname(mod$elapsed_time[3L])
  m_th <- compute_metrics(true_values = true_thetas, draws = mod$draws_theta)
  m_th <- c(m_th, ess = ess, ess_sec = ess / sec)

  if (model == "mult_bart") {
    ess <- unname(coda::effectiveSize(
      coda::as.mcmc(compute_frob_chain(true_values = true_varthetas,
                                       draws = mod$draws_theta))))
    m_va <- compute_metrics(true_values = true_varthetas, draws = mod$draws_theta)
    m_va <- c(m_va, ess = ess, ess_sec = ess / sec)
  } else {
    ess <- unname(coda::effectiveSize(
      coda::as.mcmc(compute_frob_chain(true_values = true_varthetas,
                                       draws = mod$draws_abundance))))
    m_va <- compute_metrics(true_values = true_varthetas, draws = mod$draws_abundance)
    m_va <- c(m_va, ess = ess, ess_sec = ess / sec)
  }
  tab <- cbind(theta = m_th, vartheta = m_va)
  # Add zero-inflation metrics
  if (!(model %in% c("mult_bart", "mult_ln_bart", "dm_reg", "mult_gp_sq_exp"))) {
    ess <- unname(coda::effectiveSize(
      coda::as.mcmc(compute_frob_chain(true_values = true_zetas,
                                       draws = mod$draws_zeta))))
    m_z <- compute_metrics(true_values = true_zetas, draws = mod$draws_zeta,
                           kl_fun = zanicc::compute_kl_prob)
    m_z <- c(m_z, ess = ess, ess_sec = ess / sec)
    tab <- cbind(theta = m_th, vartheta = m_va, zeta = m_z)
  }

  if (save_mod) saveRDS(object = mod, file = file.path(path_save, fname))

  if (grepl("bart", model)) {
    label_model <- paste0(model, "_", hyper$ntrees_theta)
    if (model %in% c("zanim_bart", "zanim_ln_bart"))
      label_model <- paste0(model, "_", hyper$ntrees_theta, "_", hyper$ntrees_zeta)
  }
  else label_model <- model

  tab <- as.data.frame(tab)
  tab$model <- label_model
  tab$metric <- rownames(tab)
  res <- as.data.frame(tidyr::pivot_longer(tab, cols = -c(model, metric),
                                           names_to = "parameter"))
  res <- rbind(res, data.frame(model = label_model, metric = "sec",
                               parameter = "all", value = mod$elapsed_time[3]))
  # attr(res, "time") <- mod$elapsed_time
  # rm(mod); gc()
  res
}
