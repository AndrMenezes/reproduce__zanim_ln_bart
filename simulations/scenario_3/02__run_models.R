rm(list = ls());gc()
library(ggplot2)
library(zanicc)

dir_local <- "./simulations/11__scenario_3"
dir_data <- file.path(dir_local, "data")
dir_results <- file.path(dir_local, "results")
if (!dir.exists(dir_results)) dir.create(dir_results, recursive = TRUE)

# Scenario
args <- commandArgs(trailingOnly = TRUE)

dgp <- as.character(args[1L])
n <- as.integer(args[2L])
d <- as.integer(args[3L])
p <- as.integer(args[4L])


# Hyperparameters
NTREES_THETA <- 100L
NTREES_ZETA <- 100L
NDPOST <- 5000L
NSKIP <- 5000L
NREPLICAS <- 6L

# Model specifications
list_models <- list(
  zanim_bart = list(model = "zanim_bart",
                    ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                    sparse = rep(FALSE, 2L)),
  zanim_dart = list(model = "zanim_bart",
                    ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                    sparse = rep(TRUE, 2L)),
  zanim_ln_bart = list(model = "zanim_ln_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       sparse = rep(FALSE, 2L)),
  zanim_ln_dart = list(model = "zanim_ln_bart",
                       ntrees_theta = NTREES_THETA, ntrees_zeta = NTREES_ZETA,
                       sparse = rep(TRUE, 2L))
)
N_MODELS <- length(list_models)


# Files to export results and trace back the simulation
FOUT <- file.path(dir_results, sprintf("out__dgp=%s_n=%i_d=%i_p=%i.txt", dgp, n, d, p))
LOG_FILE <- file.path(dir_results, sprintf("log__dgp=%s_n=%i_d=%i_p=%i.txt", dgp, n, d, p))


# Start simulations
# r=j=1
for (r in seq_len(NREPLICAS)) {

  # Import data
  fdat <- sprintf("sim_data_%s__n=%i_d=%i_p=%i_r=%i.rds", dgp, n, d, p, r)
  list_data <- readRDS(file = file.path(dir_data, fdat))

  Y <- list_data$Y
  X <- list_data$X
  covariates_counts <- list_data$covariates_counts
  covariates_zi <- list_data$covariates_zi
  true_vartheta <- list_data$true_vartheta
  true_theta <- list_data$true_theta
  true_zeta <- list_data$true_zeta

  # Run models
  for (j in seq_len(N_MODELS)) {

    label_model <- names(list_models)[[j]]

    cat("replica = ", r, "of", NREPLICAS, "model = ", j, "of", N_MODELS, "\n")
    # Run MCMC
    mod <- zanicc(Y = Y, X_count = X, X_zi = X, model = list_models[[j]]$model,
                  ntrees_theta = list_models[[j]]$ntrees_theta,
                  ntrees_zeta = list_models[[j]]$ntrees_zeta,
                  ndpost = NDPOST, nskip = NSKIP,
                  sparse = list_models[[j]]$sparse, covariance_type = "fa_mgp")

    # Compute metrics
    mt_count <- compute_classification_metrics(truth = 1L*(covariates_counts != 0),
                                               estimated = 1L*(mod$mppi_theta > 0.5))
    mt_zi <- compute_classification_metrics(truth = 1L*(covariates_zi != 0),
                                            estimated = 1L*(mod$mppi_zeta > 0.5))
    js_vartheta <- zanicc::compute_js(true_vartheta,
                                      apply(mod$draws_abundance, c(1, 2), mean))
    kl_theta <- zanicc::compute_kl_simplex(true_theta,
                                           apply(mod$draws_theta, c(1, 2), mean))
    kl_zeta <- mean(zanicc::compute_kl_prob(true_zeta,
                                            apply(mod$draws_zeta, c(1, 2), mean)))

    # Organise results
    tab <- data.frame(rbind(theta = mt_count, zeta = mt_zi))
    tab$parameter <- rownames(tab)
    rownames(tab) <- NULL

    res <- tidyr::pivot_longer(tab, cols = -parameter, names_to = "metric")
    res <- rbind(res, data.frame(parameter = "vartheta", metric = "js",
                                 value = js_vartheta))
    res <- rbind(res, data.frame(parameter = "theta", metric = "kl",
                                 value = kl_theta))
    res <- rbind(res, data.frame(parameter = "zeta", metric = "kl",
                                 value = kl_zeta))
    res <- rbind(res, data.frame(parameter = "all", metric = "time_sec",
                                 value = mod$elapsed_time[3L]))
    res$model <- label_model
    res$replica <- r

    # Save results
    write.table(x = res, file = FOUT,
                append = TRUE, row.names = FALSE, col.names = FALSE)
    # Update log-file
    write.table(data.frame(r, j),
                file = LOG_FILE, sep = "\t", append = TRUE, col.names = FALSE,
                row.names = FALSE, quote = FALSE)

    rm(mod); gc()

  }
}
