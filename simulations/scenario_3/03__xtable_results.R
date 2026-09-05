rm(list = ls());gc()
library(xtable)
library(zanicc)

dir_local <- "./simulations/11__scenario_3"
dir_data <- file.path(dir_local, "data")
dir_results <- file.path(dir_local, "results")


dgp <- "zanidm"
n <- c(200L, 1000L)
d <- 10L
p <- c(50L, 100L)
scenarios <- expand.grid(n = n, p = p)

list_tabs <- list_replicas <- list()
for (i in seq_len(nrow(scenarios))) {

  # Import results
  fname <- file.path(dir_results, sprintf("out__dgp=%s_n=%i_d=%i_p=%i.txt",
                                          dgp, scenarios$n[i], d, scenarios$p[i]))
  output <- read.table(file = fname)
  colnames(output) <- c("parameter", "metric", "value", "model", "replica")

  dat_longer <- output |>
    dplyr::group_by(parameter, metric, model) |>
    dplyr::summarise(value = mean(value, na.rm = TRUE),
                     nreplicas = dplyr::n(), .groups = "drop") |>
    dplyr::filter(metric %in% c("time_sec", "f1", "precision", "recall", "kl", "js"))

  list_tabs[[i]] <- dat_longer |>
    dplyr::mutate(parm_metric = paste0(parameter, "_", metric)) |>
    dplyr::select(-c(parameter, metric, nreplicas)) |>
    tidyr::pivot_wider(names_from = parm_metric, values_from = value) |>
    dplyr::mutate(n = scenarios$n[i], p = scenarios$p[i])

  list_replicas[[i]] <- dat_longer |>
    dplyr::select(model, nreplicas) |>
    dplyr::distinct() |>
    dplyr::mutate(n_sample = scenarios$n[i], p = scenarios$p[i])

}
tab <- do.call(rbind, list_tabs)
tab_replicas <- do.call(rbind, list_replicas)


# Export table to LaTeX --------------------------------------------------------

data_chosen <- tab |>
  dplyr::arrange(n, p) |>
  dplyr::select(n, p, model, theta_kl, theta_f1, theta_precision, theta_recall,
                zeta_kl, zeta_f1, zeta_precision, zeta_recall) |>
  dplyr::filter(n %in% c(200L, 1000L)) |>
  as.data.frame()

scenarios <- expand.grid(n = unique(data_chosen$n), p = unique(data_chosen$p))
scenarios <- scenarios[order(scenarios$n), ]

list_xtab <- list()
for (i in seq_len(nrow(scenarios))) {

  tab_cur <- data_chosen[data_chosen$n == scenarios$n[i] & data_chosen$p == scenarios$p[i], ]
  tab_cur$n_p <- c(
    sprintf("\\multirow{4}{*}{\\shortstack[l]{$n=%i$,\\\\ $p=%i$}}", scenarios$n[i], scenarios$p[i]),
    rep("", 3L))

  # Bold best value
  for (h in c("theta_f1", "theta_precision", "theta_recall", "zeta_f1",
              "zeta_precision", "zeta_recall")) {
    idx <- which(tab_cur[[h]] == max(tab_cur[[h]], na.rm = TRUE))
    tab_cur[[h]] <- sapply(tab_cur[[h]], function(x) {
      formatC(x = x, format = "f", digits = 4)
    })
    tab_cur[[h]][idx] <- paste0("\\textbf{", tab_cur[[h]][idx], "}")
  }
  idx <- which(tab_cur$theta_kl == min(tab_cur$theta_kl, na.rm = TRUE))
  tab_cur$theta_kl <- formatC(x = tab_cur$theta_kl, format = "f", digits = 4)
  tab_cur$theta_kl[idx] <- paste0("\\textbf{", tab_cur$theta_kl[idx], "}")
  idx <- which(tab_cur$zeta_kl == min(tab_cur$zeta_kl, na.rm = TRUE))
  tab_cur$zeta_kl <- formatC(x = tab_cur$zeta_kl, format = "f", digits = 4)
  tab_cur$zeta_kl[idx] <- paste0("\\textbf{", tab_cur$zeta_kl[idx], "}")

  list_xtab[[i]] <- tab_cur[, c("n_p", "model", "theta_kl", "theta_f1",
                                "theta_precision", "theta_recall",
                                "zeta_kl", "zeta_f1", "zeta_precision", "zeta_recall")]

}
map_models <- list("zanim_bart" = "ZANIM-BART", "zanim_dart" = "ZANIM-DART",
                   "zanim_ln_bart" = "ZANIM-LN-BART", "zanim_ln_dart" = "ZANIM-LN-DART")
xtab <- do.call(rbind, list_xtab)
xtab$model <- map_models[xtab$model]
colnames(xtab) <- c(
  "n,p", "Model",
  "$\\operatorname{KL}(\\bm{\\theta})$",
  "$\\operatorname{F}_1(\\bm{\\theta})$",
  "$\\operatorname{Prc}(\\bm{\\theta})$",
  "$\\operatorname{Rcl}(\\bm{\\theta})$",
  "$\\operatorname{KL}(\\bm{\\zeta})$",
  "$\\operatorname{F}_1(\\bm{\\zeta})$",
  "$\\operatorname{Prc}(\\bm{\\zeta})$",
  "$\\operatorname{Rcl}(\\bm{\\zeta})$"
)

add_to_row <- list(pos = as.list(c(4, 8)))
add_to_row$command <- rep("\\hdashline\n", 2L)
print(xtable::xtable(xtab),
      include.rownames = FALSE,  booktabs = TRUE, sanitize.text.function = force,
      add.to.row = add_to_row,
      size = "\\footnotesize", table.placement = "H",
      caption.placement = "top")
