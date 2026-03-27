# Function adapted from the possum package available here:
# https://github.com/spencerwoody/possum/blob/master/R/additive_summary.R#L48
#' It implements the method of lower-dimensional posterior summarisation:
#' See for details: https://www.tandfonline.com/doi/full/10.1080/10618600.2020.1796684

gam_additive_summary <- function(X, formula_ = NULL, f_samples, f = rowMeans(f_samples),
                                 alpha = 0.05,
                                 probs4quants = seq(0, 1, by = 0.005),
                                 grid_size = 100, verbose = TRUE, select = FALSE,
                                 get_partial_effects = TRUE) {

  p <- ncol(X)
  # Rename covariates if necessary
  covariate_names <- colnames(X)
  if (is.null(covariate_names)) colnames(X) <- covariate_names <- paste0("x_", seq_len(p))

  # Formula
  if (is.null(formula_)) {
    formula_ <- paste(sprintf("s(%s)", covariate_names), collapse = " + ")
    formula_ <- as.formula(paste0("y ~ ", formula_))
  }

  # Data frame for use in gam function
  data_ <- as.data.frame(X)
  data_$y <- f

  # Data frame for making the projection
  data_est <- apply(X, 2, quantile, probs = probs4quants)
  data_est <- as.data.frame(data_est)

  # Fitting gam
  cat("Fitting the GAM model...\n")
  ini <- proc.time()
  gam_fit <- mgcv::gam(formula = formula_, data = data_, select = select)
  elapsed <- proc.time() - ini

  # gam_terms <- stats::predict(gam_fit, type = "terms", newdata = df_est)

  X_basis <- stats::model.matrix(gam_fit)
  X_basis_est <- stats::model.matrix(gam_fit, newdata = data_est)

  basis_names <- colnames(X_basis)

  V <- stats::vcov(gam_fit, dispersion = 1)
  Q <- crossprod(V, crossprod(X_basis, f_samples))
  fitted_values <- X_basis %*% Q

  # gam_fitMat <- X_basis_est %*% Q
  partial_effects <- NULL
  if (get_partial_effects) {
    cat("Computing the projected posteriors terms...\n")

    list_terms <- vector(mode = "list", length = p)
    for (j in seq_len(p)) {
      if (verbose) cat(sprintf("Term %i out of %i...\n", j, p))

      # Slice the matrices for the current term
      terms_idx <- which(grepl(covariate_names[j], basis_names))
      X_basis_cur <- X_basis_est[, terms_idx, drop = FALSE]
      Q_cur <- Q[terms_idx, , drop = FALSE]

      # Compute the projected posterior draws
      projected_posterior <- X_basis_cur %*% Q_cur

      # This only happen if the number of basis is 1, which I believe doesn't make sense
      if (length(terms_idx) == 1)
        projected_posterior <- projected_posterior - mean(projected_posterior)

      list_terms[[j]] <- data.frame(term = covariate_names[j],
                                    x = data_est[, covariate_names[j]],
                                    f_mean = rowMeans(projected_posterior),
                                    f_lo95 = apply(projected_posterior, 1, quantile, probs = 0.05/2),
                                    f_hi95 = apply(projected_posterior, 1, quantile, probs = 1 - 0.05/2),
                                    f_lo80 = apply(projected_posterior, 1, quantile, probs = 0.2/2),
                                    f_hi80 = apply(projected_posterior, 1, quantile, probs = 1 - 0.2/2),
                                    f_lo50 = apply(projected_posterior, 1, quantile, probs = 0.5/2),
                                    f_hi50 = apply(projected_posterior, 1, quantile, probs = 1 - 0.5/2))
    }
    partial_effects <- do.call(rbind, list_terms)
  }

  # Compute the R2 summary statistics for all the samples
  f_bar <- colMeans(f_samples)
  SST <- colSums(sweep(f_samples, 2, f_bar)^2)
  SSR <- colSums((f_samples - fitted_values)^2)

  list(gam_fit = gam_fit, partial_effects = partial_effects,
       fitted_values = fitted_values, summaryRsq =  1 - SSR / SST,
       elapsed_time = elapsed)
}

#' Function to get a quick plot of the partial effects
plot_partial_effects <- function(data) {
  ggplot(data) +
    # geom_hline(yintercept = 0) +
    facet_wrap(~term, scale = "free") +
    geom_ribbon(aes(x, ymin = f_lo80, ymax = f_hi80),
                fill = "grey80", alpha = 0.5) +
    geom_ribbon(aes(x, ymin = f_lo50, ymax = f_hi50),
                fill = "grey60", alpha = 0.5) +
    geom_line(aes(x, f_mean), col = "black") +
    geom_rug(aes(x, f_mean), sides = "b", alpha = 0.25) +
    labs(x = "Term", y = "Partial effect")
}
