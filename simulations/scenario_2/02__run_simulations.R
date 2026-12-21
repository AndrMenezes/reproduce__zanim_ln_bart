rm(list = ls());gc()

# Extract command arguments from terminal using Rscript
args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 3) {
  stop("Usage: Rscript run_simulation.R <sample size> <dimension> <dgp>")
}

# Globals
I <- as.integer(args[1L]) # sample size
J <- as.integer(args[2L]) # dimension
H <- as.integer(args[3L]) # dimension

# H=I=J=1L

N_REPLICAS <- 6L
DIMENSION <- c(20L, 40L, 100L)[J]
N_SAMPLES <- c(200L, 500L, 1000L)[I]
DGP <- c("zanim_ln", "zanidm")[H]
cat(sprintf("Running DGP=%d dimension=%s and sample size=%d \n", DGP, DIMENSION, N_SAMPLES))


# Packages
library(zanicc)
library(parallel)
source("./_run_models.R")
source("./_models_specification.R")

# Local path
path_local <- "./simulations/scenario_2/"
path_data <- "./data"
path_res <- sprintf("./results/%", dgp)

# Files to export results and track back
FOUT <- file.path(path_res, paste0("out_d", DIMENSION, "_n", N_SAMPLES, ".txt"))
LOG_FILE <- file.path(path_res, paste0("log_d", DIMENSION, "_n", N_SAMPLES, ".txt"))

# Indices to select the data
idx <- seq_len(N_SAMPLES)
# r=i=1

for (i in seq_len(LEN_MODELS)) {

  hyper_cur <- MODELS_SPECS[[i]]

  # (I tried parallel this, but it is worse, especially when n is large)
  # Run given model for a replica
  lapply(X = seq_len(N_REPLICAS), FUN = function(r) {

    # Import data
    ff <- file.path(path_data, paste0("sim_data_", dgp, "__d=", DIMENSION, "_r=", r, ".rds"))
    dat <- readRDS(file = ff)
    Y <- dat$Y[idx, ]
    X <- dat$X[idx, ]
    true_thetas <- dat$true_thetas[idx, ]
    true_varthetas <- dat$true_varthetas[idx, ]
    true_zetas <- dat$true_zetas[idx, ]
    out <- run_models(Y = Y, X = X, hyper = hyper_cur,
                      true_thetas = true_thetas,
                      true_varthetas = true_varthetas,
                      true_zetas = true_zetas)
    out$replica <- r
    # Export results
    write.table(x = out, file = FOUT,
                append = TRUE, row.names = FALSE, col.names = FALSE)
    # Update log-file
    write.table(data.frame(r, i),
                file = LOG_FILE, sep = "\t", append = TRUE, col.names = FALSE,
                row.names = FALSE, quote = FALSE)
    return(TRUE)
  })
}
gc();

cat(sprintf("\n Finished dimension=%d and sample size=%d \n", DIMENSION, N_SAMPLES))
