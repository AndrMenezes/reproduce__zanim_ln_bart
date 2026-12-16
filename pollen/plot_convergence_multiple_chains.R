library(ggplot2)

draws_a_lambda_hyperprior <-  readRDS("./pollen/draws_a_lambda_hyperprior.rds")

nchain <- length(draws_a_lambda_hyperprior)
niter <- length(draws_a_lambda_hyperprior[[1]])
data_ <- data.frame(iter = rep(1:niter, times = nchain),
                    chain = rep(1:nchain, each = niter),
                    value = unlist(draws_a_lambda_hyperprior))

ggplot(data_[data_$iter>5000L, ], aes(x = iter, y = value, col = factor(chain))) +
  geom_line()


post <- matrix(unlist(draws_a_lambda_hyperprior), ncol = nchain)
dim(post)

burnin <- 5000L

post_array <- array(post, dim = c(nrow(post), ncol(post), 1),
                    dimnames = list(NULL, NULL, "a_lambda"))
post_array <- posterior::as_draws(post_array)

posterior::rhat(post_array)
posterior::rhat(post_array[-seq_len(burnin),, ])

# Covariance
draws_chol_Sigma_V <- readRDS("./pollen/draws_chol_Sigma_V.rds")
dim(draws_chol_Sigma_V[[1]])
d <- dim(draws_chol_Sigma_V[[1]])[2] + 1L
B <- qr.Q(qr(stats::contr.sum(d)))
niter <- dim(draws_chol_Sigma_V[[1]])[3]
nchain <- length(draws_chol_Sigma_V)
chains_det <- lapply(draws_chol_Sigma_V, function(x) {
  sapply(seq_len(niter), function(k) det(crossprod(x[,,k])))
})
data_ <- data.frame(iter = rep(1:niter, times = nchain),
                    chain = rep(1:nchain, each = niter),
                    value = unlist(chains_det))

ggplot(data_[data_$iter > 5000, ], aes(x = iter, y = value, col = factor(chain))) +
  geom_line()
