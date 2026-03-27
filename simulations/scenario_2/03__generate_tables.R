rm(list = ls())

args <- commandArgs(trailingOnly = TRUE)

H <- as.integer(args[1L]) # sample size

path_local <- "./simulations/scenario_2/results"
dgp <- c("zanim_ln", "zanidm")[H]
caption <- c("DGP is ZANIM-LN", "DGP is ZANIDM")[H]
path_res <- file.path(path_local, dgp)
files <- list.files(path = path_res, pattern = ".txt")

models_order <- c("zanim_bart_100_20", "zanim_ln_bart_100_20",
                  "zanidm_reg", "dm_reg",
                  "mult_bart_100", "mult_ln_bart_100", "mult_gp_sq_exp")
models_label <- c("zanim_bart_100" = "ZANIM-BART",
                  "zanim_ln_bart_100" = "ZANIM-LN-BART",
                  "zanidm_reg" = "ZANIDM-reg",
                  "dm_reg" = "DM-reg",
                  "mult_bart_100" = "ML-BART",
                  "mult_ln_bart_100" = "MLN-BART",
                  "mult_gp_sq_exp" = "MLN-GP")
n_models <- length(models_order)



d <- c(20, 40)
n <- c(200, 500, 1000L)

k <- 1L
list_tabs <- list()
# i=j=1
for (j in seq_along(d)) {
  for (i in seq_along(n)) {
    # if ((j == 2) && (i == 2)) next
    # Import data
    # sprintf("Running dimesion=%d and sample size=%d \n", DIMENSION, N_SAMPLES)
    data_res <- read.table(file.path(path_res, sprintf("out_d%d_n%d.txt", d[j], n[i])))
    colnames(data_res) <- c("model", "metric", "parameter", "value", "replica")
    # Average over replica
    data_res <- data_res |>
      dplyr::group_by(model, metric, parameter) |>
      dplyr::summarise(value = mean(value), .groups = "drop")
    data_time <- data_res[data_res$parameter == "all", ]
    tab_cur <- tidyr::pivot_wider(
      data_res[data_res$parameter != "all", ], names_from = "metric",
      values_from = "value") |>
      tidyr::pivot_wider(names_from = "parameter",
                         values_from = c(kl, frob, abs_diff, coverage_95, coverage_50,
                                         ess, ess_sec)) |>
      dplyr::left_join(dplyr::rename(data_time[, c("model", "value")], time_sec = value),
                       by = "model") |>
      dplyr::mutate(model = forcats::fct_relevel(model, models_order)) |>
      dplyr::arrange(model) |>
      dplyr::mutate(sample_size = c(sprintf("\\multirow{%d}{*}{$%d$}", n_models, n[i]), rep("", n_models-1L)),
                    dimension = c(sprintf("\\multirow{%d}{*}{$%d$}", n_models, d[j]), rep("", n_models-1L))) |>
      dplyr::select(dimension, sample_size, model,
                    kl_theta,
                    coverage_95_theta,
                    kl_vartheta,
                    coverage_95_vartheta,
                    kl_zeta,
                    coverage_95_zeta,
                    time_sec)
    # Bold best value
    for (h in c("kl_theta", "kl_vartheta", "kl_zeta")) {
      idx <- which(tab_cur[[h]] == min(tab_cur[[h]], na.rm = TRUE))
      tab_cur[[h]] <- sapply(tab_cur[[h]], function(x) {
        if (is.na(x)) return("")
        else return(formatC(x = x, format = "f", digits = 4))
      })
      tab_cur[[h]][idx] <- paste0("\\textbf{", tab_cur[[h]][idx], "}")
    }

    idx <- which.min(abs(tab_cur$coverage_95_vartheta - 0.95))
    tab_cur$coverage_95_vartheta <- formatC(x = tab_cur$coverage_95_vartheta, format = "f", digits = 4)
    tab_cur$coverage_95_vartheta[idx] <- paste0("\\textbf{", tab_cur$coverage_95_vartheta[idx], "}")

    idx <- which.min(abs(tab_cur$coverage_95_theta - 0.95))
    tab_cur$coverage_95_theta <- formatC(x = tab_cur$coverage_95_theta, format = "f", digits = 4)
    tab_cur$coverage_95_theta[idx] <- paste0("\\textbf{", tab_cur$coverage_95_theta[idx], "}")

    # idx <- which.min(abs(tab_cur$coverage_50_theta - 0.95))
    # tab_cur$coverage_50_theta <- formatC(x = tab_cur$coverage_50_theta, format = "f", digits = 4)
    # tab_cur$coverage_50_theta[idx] <- paste0("\\textbf{", tab_cur$coverage_50_theta[idx], "}")

    mm <- min(abs(tab_cur$coverage_95_zeta - 0.95), na.rm = TRUE)
    idx <- which(abs(tab_cur$coverage_95_zeta - 0.95) == mm)
    tab_cur$coverage_95_zeta <- sapply(tab_cur$coverage_95_zeta, function(x) {
        if (is.na(x)) return("")
        else return(formatC(x = x, format = "f", digits = 4))
      })
    tab_cur$coverage_95_zeta[idx] <- paste0("\\textbf{", tab_cur$coverage_95_zeta[idx], "}")

    list_tabs[[k]] <- tab_cur
    k <- k + 1L
  }
}
tab <- do.call(rbind, list_tabs)
tab$model <- models_label[tab$model]
colnames(tab) <- c(
  "$d$", "$n$", "Model",
  "$\\operatorname{KL}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{KL}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{KL}\\left(\\bm{\\zeta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\zeta}\\right)$",
  # "ESS",
  "Time (sec)"
)
add_to_row <- list(pos = as.list(c(7, 14, 21, 28, 35)))
add_to_row$command <- rep("\\hdashline\n", 5L)
print(xtable::xtable(tab, digits = c(rep(0, 10), 1),
                     caption = caption),
      file = file.path(path_local, "tables.tex"), append = TRUE,
      include.rownames = FALSE,  booktabs = TRUE, sanitize.text.function = force,
      add.to.row = add_to_row, size = "\\footnotesize", table.placement = "H",
      caption.placement = "top")
