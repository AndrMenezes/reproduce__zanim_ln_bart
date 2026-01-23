#' Wrapper function around ZIDM package to fit ZIDM with spike-slab prior on the
#' regression coefficients
fit_zidm <- function(Y, X_theta, X_zeta, n_iter = 20000L, n_thin = 10L,
                     n_burnin = 1000L) {
  n_sample <- nrow(Y)
  d <- ncol(Y)

  mod <- ZIDM::ZIDMbvs_R(Z = Y, X = X_theta, X_theta = X_zeta, iterations = n_iter,
                         thin = n_thin)
  # Perform burn-in
  to_rmv <- seq_len(n_burnin)
  beta_alpha <- mod[["beta_gamma"]][, , -to_rmv]
  beta_zeta <- mod[["beta_theta"]][, , -to_rmv]
  # Compute the linear predictions and map to the parameter space
  ndpost <- dim(beta_alpha)[3L]
  alphas <- thetas <- zetas <- array(dim = c(n_sample, d, ndpost))
  X_theta_wint <- cbind(1, X_theta)
  X_zeta_wint <- cbind(1, X_zeta)
  for (t in seq_len(ndpost)) {
    for (j in seq_len(d)) {
      alphas[,j,t] <- exp(X_theta_wint %*% as.matrix(beta_alpha[j,,t]))
      zetas[,j,t] <- stats::plogis(X_zeta_wint %*% as.matrix(beta_zeta[j,,t]),
                                   lower.tail = FALSE)
    }
    thetas[,,t] <- sweep(alphas[,,t], MARGIN = 1, STATS = rowSums(alphas[,,t]), FUN = "/")
  }
  # Abundance
  psis <- mod$cc[, ,-to_rmv]
  tn <- apply(psis, c(1, 3), sum)
  varthetas <- sweep(x = psis, MARGIN = c(1, 3), STATS = tn, FUN = "/")

  # Marginal posterior-probability of inclusion
  mppi_count <- t(apply(mod$varphi[ ,-1, -to_rmv ], c(1, 2), mean))
  mppi_zi <- t(apply(mod$zeta[ ,-1, -to_rmv ], c(1, 2), mean))

  list(obj = mod, alphas = alphas, zetas = zetas, thetas = thetas,
       varthetas = varthetas, mppi_count = mppi_count, mppi_zi = mppi_zi)
}

posterior_predictive_zidm <- function(n_trials, draws_alphas, draws_zetas) {
  n_sample <- dim(draws_alphas)[1L]
  d <- dim(draws_alphas)[2L]
  ndpost <- dim(draws_alphas)[3L]
  y_rep <- array(data = NA_integer_, dim = c(ndpost, n_sample, d))
  for (i in seq_len(n_sample)) {
    for (t in seq_len(ndpost)) {
      y_rep[t,i,] <- zanidist::rzanidm(n = 1L, size = n_trials[i],
                                       alpha = draws_alphas[i,,t],
                                       zeta = draws_zetas[i,,t])
    }
  }
  y_rep
}

lpd_zidm <- function(Y, draws_alphas, draws_zetas, ncores = 10L) {

  seq_ind <- seq_len(nrow(Y))
  ndpost <- dim(draws_alphas)[3L]
  ini <- proc.time()
  ll_zidm <- mclapply(X = seq_len(ndpost), FUN = function(t) {
    sapply(seq_ind, function(i) {
      zanidist::dzanidm(x = Y[i, ], alpha = draws_alphas[i,,t],
                        zeta = draws_zetas[i,,t], log = TRUE)
    })
  }, mc.cores = ncores)
  end <- proc.time() - ini
  do.call(rbind, ll_zidm)
}


# log-likelihood DM  -----------------------------------------------------------


fit_dm <- function(Y, X, n_iter = 20000L, n_thin = 10L, n_burnin = 1000L) {
  n_sample <- nrow(Y)
  d <- ncol(Y)

  mod <- ZIDM::DMbvs_R(Z = Y, X = X, iterations = n_iter, thin = n_thin)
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

  list(obj = mod, alphas = alphas, thetas = thetas, varthetas = varthetas,
       mppi_count = mppi_count)
}

posterior_predictive_dm <- function(n_trials, draws_alphas) {
  n_sample <- dim(draws_alphas)[1L]
  d <- dim(draws_alphas)[2L]
  ndpost <- dim(draws_alphas)[3L]
  y_rep <- array(data = NA_integer_, dim = c(ndpost, n_sample, d))
  for (i in seq_len(n_sample)) {
    for (t in seq_len(ndpost)) {
      a <- stats::rgamma(n = d, shape = draws_alphas[i, ,t], rate = 1.0)
      y_rep[t,i,] <- stats::rmultinom(n = 1L, size = n_trials[i], prob = a)[, 1L]
    }
  }
  y_rep
}

#' Y and a0 should have same dimension, n\times d, that is, we have
#' subject-specific predictions.
.ddirichletmultinomial <- function(Y, a0) {
  s_a0 <- rowSums(a0)
  sum_row_y <- rowSums(Y)
  t0 <- lgamma(s_a0) - rowSums(lgamma(a0))
  t1 <- rowSums(lgamma(Y + a0)) - lgamma(s_a0 + sum_row_y)
  # Constant that depends only the data
  t2 <- lgamma(sum_row_y + 1L) - rowSums(lgamma(Y + 1L))
  return(t0 + t1 + t2)
}

lpd_dm <- function(Y, draws_alphas, printevery = 100L) {
  dim(draws_alphas)
  ndpost <- dim(draws_alphas)[3L]
  nobs <- dim(draws_alphas)[1L]
  lpl <- matrix(nrow = ndpost, ncol = nobs)
  for (t in seq_len(ndpost)) {
    if (t %% printevery == 0L) cat(t, "\n")
    lpl[t, ] <- .ddirichletmultinomial(Y = Y, a0 = draws_alphas[, , t])
  }
  lpl
}
