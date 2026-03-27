#' Wrapper function around ZIDM package to fit ZIDM regression model with
#' spike-slab prior on the regression coefficients
#' @param Y count matrix
#' @param X_alpha,X_zeta covariates matrix
#' @param n_iter,n_thin,n_skip number of posterior iterations, burn-in and thinning.
#' @param sigma2_beta_gamma,sigma2_beta_theta prior variance for the regression coefficients.
#' @param a_varphi,b_varphi hyperprameters of the spike-&-slab prior for the regression
#' coefficients of the count components. Default values is uniform prior, that is a_varphi=b_varphi=1.
#' @param a_zeta,b_zeta hyperprameters of the spike-&-slab prior for the regression
#' coefficients of the zero-inflation components. Default values is uniform prior,
#' that is, a_zeta=b_zeta=1.
fit_zidm <- function(Y, X_theta, X_zeta, n_iter = 20000L, n_thin = 10L,
                     n_burnin = 1000L, out_mod = TRUE,
                     sigma2_beta_gamma = sqrt(5), sigma2_beta_theta = sqrt(5),
                     a_varphi = 1, b_varphi = 1, a_zeta = 1, b_zeta = 1, seed = 1) {
  n_sample <- nrow(Y)
  d <- ncol(Y)

  ini <- proc.time()
  mod <- ZIDM::ZIDMbvs_R(Z = Y, X = X_theta, X_theta = X_zeta, iterations = n_iter,
                         thin = n_thin, sigma2_beta_gamma = sigma2_beta_gamma,
                         sigma2_beta_theta = sigma2_beta_theta, a_varphi = a_varphi,
                         b_varphi = b_varphi, a_zeta = a_zeta, b_zeta = b_zeta,
                         seed = seed)
  elapsed_time <- proc.time() - ini

  # Perform burn-in
  to_rmv <- seq_len(n_burnin)
  beta_alpha <- mod[["beta_gamma"]][, , -to_rmv]
  beta_zeta <- mod[["beta_theta"]][, , -to_rmv]
  # Compute the linear predictions and map to the parameter space
  ndpost <- dim(beta_alpha)[3L]
  alphas <- thetas <- zetas <- array(dim = c(n_sample, d, ndpost))
  X_theta_wint <- cbind(1, X_theta)
  X_zeta_wint <- cbind(1, X_zeta)
  for (k in seq_len(ndpost)) {
    for (j in seq_len(d)) {
      alphas[,j,k] <- exp(X_theta_wint %*% as.matrix(beta_alpha[j,,k]))
      zetas[,j,k] <- stats::plogis(X_zeta_wint %*% as.matrix(beta_zeta[j,,k]),
                                   lower.tail = FALSE)
    }
    thetas[,,k] <- sweep(alphas[,,k], MARGIN = 1, STATS = rowSums(alphas[,,k]), FUN = "/")
  }
  # Abundance
  psis <- mod$cc[, ,-to_rmv]
  tn <- apply(psis, c(1, 3), sum)
  varthetas <- sweep(x = psis, MARGIN = c(1, 3), STATS = tn, FUN = "/")

  # Marginal posterior-probability of inclusion (-1 to remove the intercept)
  mppi_count <- t(apply(mod$varphi[ ,-1, -to_rmv ], c(1, 2), mean))
  mppi_zi <- t(apply(mod$zeta[ ,-1, -to_rmv ], c(1, 2), mean))

  list(obj = if (out_mod) mod else NULL, alphas = alphas, zetas = zetas, thetas = thetas,
       varthetas = varthetas, mppi_count = mppi_count, mppi_zi = mppi_zi,
       elapsed_time = elapsed_time)
}


fit_dm <- function(Y, X, n_iter = 20000L, n_thin = 10L, n_burnin = 1000L,
                   out_mod = TRUE, a_varphi = 1, b_varphi = 1) {
  n_sample <- nrow(Y)
  d <- ncol(Y)

  ini <- proc.time()
  mod <- ZIDM::DMbvs_R(Z = Y, X = X, iterations = n_iter, thin = n_thin,
                       a_varphi = a_varphi, b_varphi = b_varphi)
  elapsed_time <- proc.time() - ini

  # Perform burn-in
  to_rmv <- seq_len(n_burnin)
  beta_alpha <- mod[["beta_gamma"]][, , -to_rmv]
  # Compute the linear predictions and map to the parameter space
  ndpost <- dim(beta_alpha)[3L]
  alphas <- thetas <- array(dim = c(n_sample, d, ndpost))
  X_wint <- cbind(1, X)
  for (t in seq_len(ndpost)) {
    for (j in seq_len(d)) {
      alphas[,j,t] <- exp(X_wint %*% as.matrix(beta_alpha[j,,t]))
    }
    thetas[,,t] <- sweep(alphas[,,t], MARGIN = 1, STATS = rowSums(alphas[,,t]), FUN = "/")
  }
  # Abundance
  psis <- mod$cc[, ,-to_rmv]
  tn <- apply(psis, c(1, 3), sum)
  varthetas <- sweep(x = psis, MARGIN = c(1, 3), STATS = tn, FUN = "/")

  # Marginal posterior-probability of inclusion
  mppi_count <- t(apply(mod$varphi[ ,-1, -to_rmv ], c(1, 2), mean))

  list(obj = if (out_mod) mod else NULL, alphas = alphas, thetas = thetas,
       varthetas = varthetas, mppi_count = mppi_count, elapsed_time = elapsed_time)
}

posterior_predictive_dm <- function(n_trials, draws_alphas, printevery = 100L,
                                    relative = TRUE) {
  n_sample <- dim(draws_alphas)[1L]
  d <- dim(draws_alphas)[2L]
  ndpost <- dim(draws_alphas)[3L]
  y_rep <- array(data = NA_integer_, dim = c(ndpost, n_sample, d))
  for (k in seq_len(ndpost)) {
    if (k %% printevery == 0L) cat(k, "\n")
    for (i in seq_len(n_sample)) {
      a <- stats::rgamma(n = d, shape = draws_alphas[i, ,k], rate = 1.0)
      p <- a / sum(a)
      y_rep[k,i,] <- stats::rmultinom(n = 1L, size = n_trials[i], prob = p)[, 1L]
    }
  }
  if (relative) {
    y_rep <- sweep(y_rep, MARGIN = c(1, 2),
                   STATS = apply(y_rep, c(1, 2), sum), FUN = "/")
    y_rep[is.na(y_rep)] <- 0.0
  }
  y_rep
}

posterior_predictive_zidm <- function(n_trials, draws_alphas, draws_zetas,
                                      printevery = 100L, relative = TRUE) {
  n_sample <- dim(draws_alphas)[1L]
  d <- dim(draws_alphas)[2L]
  ndpost <- dim(draws_alphas)[3L]
  y_rep <- array(data = NA_integer_, dim = c(ndpost, n_sample, d))
  for (k in seq_len(ndpost)) {
    if (k %% printevery == 0L) cat(k, "\n")
    for (i in seq_len(n_sample)) {
      y_rep[k,i,] <- zanicc::rzanidm(n = 1L, size = n_trials[i],
                                     alpha = draws_alphas[i,,k],
                                     zeta = draws_zetas[i,,k])
    }
  }
  if (relative) {
    y_rep <- sweep(y_rep, MARGIN = c(1, 2),
                   STATS = apply(y_rep, c(1, 2), sum), FUN = "/")
    y_rep[is.na(y_rep)] <- 0.0
  }
  y_rep
}
