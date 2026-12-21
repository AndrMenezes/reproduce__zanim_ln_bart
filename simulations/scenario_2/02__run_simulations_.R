rm(list = ls());gc()

# Packages
library(zanicc)
library(fido)
source("./simulations/scenario_2/_run_models.R")

# Extract command arguments from terminal using Rscript
args <- commandArgs(trailingOnly = TRUE)

# Globals
I <- as.integer(args[1L]) # sample size
J <- as.integer(args[2L]) # dimension
H <- as.integer(args[3L]) # DGP

# I <- 1L # sample size
# J <- 1L # dimension
# H <- 2L # DGP

N_REPLICAS <- 6L
N_SAMPLES <- c(200L, 500L, 1000L)[I]
DIMENSION <- c(20L, 40L, 100L)[J]
DGP <- c("zanidm", "zanim_ln")[H]
cat(sprintf("Running DGP=%s, dimension=%i, and sample size=%i \n",
            DGP, DIMENSION, N_SAMPLES))

# Local path
dir_local <- "./simulations/scenario_2"
dir_data <- file.path(dir_local, "data")
dir_res <- file.path(dir_local, sprintf("results/%s_d=%i_n=%i", DGP, DIMENSION, N_SAMPLES))
if (!dir.exists(dir_res)) dir.create(dir_res, recursive = TRUE)

# Files to export results and track progress
FOUT <- file.path(dir_res, "metrics.txt")
LOG_FILE <- file.path(dir_res, "log.txt")

# Indices to select the data
idx <- seq_len(N_SAMPLES)

# Models specifications
NDPOST <- 5000L
NSKIP <- 5000L
MODELS_SPECS <- list(
  ml_bart = list(model = "ml_bart", ndpost = NDPOST, nskip = NSKIP,
                 ntrees_theta = 100L),
  mln_bart = list(model = "mln_bart", ndpost = NDPOST, nskip = NSKIP,
                  ntrees_theta = 100L, covariance_type = "fa_mgp"),
  zanim_bart = list(model = "zanim_bart",
                    ndpost = NDPOST, nskip = NSKIP, ntrees_theta = 100L,
                    ntrees_zeta = 100L),
  zanim_ln_bart = list(model = "zanim_ln_bart",
                       ndpost = NDPOST, nskip = NSKIP, ntrees_theta = 100L,
                       ntrees_zeta = 100L, covariance_type = "fa_mgp"),
  zanidm_sp = list(model = "zanidm_sp", ndpost = NDPOST, nskip = NSKIP,
                   df_bs = 3L),
  zanim_sp = list(model = "zanim_sp", ndpost = NDPOST, nskip = NSKIP,
                  df_bs = 3L),
  zanidm_reg = list(model = "zanidm_reg", ndpost = NDPOST, nskip = NSKIP),
  dm_reg = list(model = "dm_reg", ndpost = NDPOST, nskip = NSKIP),
  mult_gp_sq_exp = list(model = "mult_gp_sq_exp", ndpost = NDPOST)
)
LEN_MODELS <- length(MODELS_SPECS)

r <- 1L
# Replicates
for (r in seq_len(N_REPLICAS)) {
  # Import data
  ff <- file.path(dir_data, sprintf("sim_data_%s__d=%i_r=%i.rds", DGP, DIMENSION, r))
  dat <- readRDS(file = ff)
  Y <- dat$Y[idx, ]
  X <- dat$X[idx, ]
  true_thetas <- dat$true_thetas[idx, ]
  true_varthetas <- dat$true_varthetas[idx, ]
  true_zetas <- dat$true_zetas[idx, ]
  true_structural_zeros <- 1L - dat$Z[idx, ]
  # Fit models and compute metrics
  for (k in seq_len(LEN_MODELS)) {
    cat("replica", r, "of", N_REPLICAS, "\n")
    cat("model:",  MODELS_SPECS[[k]]$model, k, "of", LEN_MODELS, "\n")
    res <- run_models(Y = Y, X = X, true_thetas = true_thetas,
                      true_varthetas = true_varthetas, true_zetas = true_zetas,
                      true_structural_zeros = true_structural_zeros,
                      hyper = MODELS_SPECS[[k]],
                      save_mod = FALSE)
    cat("\n\n")
    res$replica <- r
    # Export results
    write.table(x = res, file = FOUT,
                append = TRUE, row.names = FALSE, col.names = FALSE)
    # Update log-file
    write.table(data.frame(r, k),
                file = LOG_FILE, sep = "\t", append = TRUE, col.names = FALSE,
                row.names = FALSE, quote = FALSE)
  }
}
