compute_metrics <- function(true_values, draws,
                            div_fun = zanicc::compute_kl_simplex) {
  estimates = apply(draws, c(1, 2), mean)
  q_lo_95 <- apply(draws, c(1, 2), quantile, probs = 0.025)
  q_up_95 <- apply(draws, c(1, 2), quantile, probs = 0.975)
  c(divergence = mean(div_fun(true_values, estimates)),
    coverage_95 = zanicc::compute_coverage(true_values, q_lo_95, q_up_95))
}

# Default hyper-parameters
# .hyper <- list(model = "ml_bart", ndpost = 1000L, nskip = 1000L,
#                ntrees_theta = 20L, ntrees_zeta = 20L, covariance_type = "fa_mgp",
#                df_bs = 6L)

#' Wrapper function to run models and compute statistics of predictions against the
#' true values.
run_models <- function(Y, X,
                       true_thetas, true_varthetas, true_zetas,
                       true_structural_zeros,
                       hyper,
                       save_mod = FALSE, path_save = NULL,
                       fname = "mod.rds") {
  d <- ncol(Y)
  n <- nrow(Y)

  model <- match.arg(hyper$model, c("ml_bart", "mln_bart",
                                    "zanim_bart", "zanim_ln_bart",
                                    "zanim_sp", "zanidm_sp",
                                    "zanidm_reg", "dm_reg", "mult_gp_sq_exp"))

  if (grepl("bart", model)) {
    label_model <- paste0(model, "_", hyper$ntrees_theta)
    if (model %in% c("zanim_bart", "zanim_ln_bart"))
      label_model <- paste0(model, "_", hyper$ntrees_theta, "_", hyper$ntrees_zeta)
  } else label_model <- model

  # Add intercept for regression models
  if (model %in% c("zanidm_reg", "dm_reg")) X <- cbind(1, X)
  if (model %in% c("zanim_sp", "zanidm_sp")) {
    # X2int <- model.matrix(~ . ^2, data = as.data.frame(X))
    Xbs <- lapply(seq_len(ncol(X)),
                  function(j) splines::bs(X[, j], df = hyper$df_bs, intercept = FALSE))
    X <- do.call(cbind, Xbs)
    model <- if (label_model == "zanim_sp") "zanim_reg" else "zanidm_reg"
  }

  if (model == "mult_gp_sq_exp") {
    ini <- proc.time()
    fit <- fido::basset(t(Y), t(X), Theta = function(X) matrix(0, d - 1, n),
                        Gamma = function(X) fido::SE(X, sigma = 1),
                        n_samples = hyper$ndpost)
    elapse <- proc.time() - ini
    fit_p <- fido::to_proportions(fit)
    mod <- list(draws_theta = aperm(fit_p$Lambda, c(2, 1, 3)),
                draws_vartheta = aperm(fit_p$Eta, c(2, 1, 3)),
                elapsed_time = elapse)
    rm(fit); gc()
  } else {
    mod <- zanicc(Y = Y, X_count = X, X_zi = X, model = model,
                  ntrees_theta = hyper$ntrees_theta,
                  ntrees_zeta = hyper$ntrees_zeta, ndpost = hyper$ndpost,
                  nskip = hyper$nskip, covariance_type = hyper$covariance_type,
                  keep_draws = TRUE)
  }

  # Compute metrics
  metrics <- compute_metrics(true_values = true_thetas,
                             draws = mod$draws_theta,
                             div_fun = zanicc::compute_kl_simplex)
  names(metrics) <- c("kl_theta", "coverage_95_theta")
  if (model != "ml_bart") {
    metrics_vartheta <- compute_metrics(true_values = true_varthetas,
                                        draws = mod$draws_vartheta,
                                        div_fun = zanicc::compute_js)
    names(metrics_vartheta) <- c("kl_vartheta", "coverage_95_vartheta")
    metrics <- c(metrics, metrics_vartheta)
  }
  if (model %in% c("zanim_bart", "zanim_ln_bart", "zanim_reg", "zanidm_reg")) {
    metrics_zeta <- compute_metrics(true_values = true_zetas,
                                    draws = mod$draws_zeta,
                                    div_fun = zanicc::compute_js)
    names(metrics_zeta) <- c("kl_zeta", "coverage_95_zeta")

    is_zero <- Y == 0L
    by_category <- lapply(seq_len(d), function(j) {
      per_draw <- lapply(seq_len(dim(mod$draws_vartheta)[3L]), function(k) {
        compute_classification_metrics(
          truth = true_structural_zeros[is_zero[, j], j],
          estimated = as.integer(mod$draws_vartheta[is_zero[, j], j, k] == 0L))
      })
      colMeans(do.call(rbind, per_draw))
    })
    # Average over categories
    metrics_structural <- colMeans(do.call(rbind, by_category))
    metrics <- c(metrics, metrics_zeta, metrics_structural)
  }
  metrics <- c(metrics, runtime = unname(mod$elapsed_time[3L]))

  tab <- as.data.frame(metrics)
  tab$model <- label_model
  tab$parameter <- rownames(tab)
  rownames(tab) <- NULL
  colnames(tab)[1L] <- "value"
  tab <- tab[, c("model", "parameter", "value")]
  if (save_mod) saveRDS(object = mod, file = file.path(path_save, fname))
  return(tab)
}
