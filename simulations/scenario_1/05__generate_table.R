rm(list = ls())
library(fido)
library(zanicc)
library(ggplot2)
library(cowplot)

path_local <- "./simulations/scenario_1"
path_results_zanim <- file.path(path_local, "results_sim_zanim")
path_results_zanidm <- file.path(path_local, "results_sim_zanidm")
path_results_zanim_ln <- file.path(path_local, "results_sim_zanim_ln")
path_results_mln <- file.path(path_local, "results_sim_mln")

# Import results
tab_zanim <- readRDS(file = file.path(path_results_zanim, "table_summary.rds"))
tab_zanidm <- readRDS(file = file.path(path_results_zanidm, "table_summary.rds"))
tab_zanim_ln <- readRDS(file = file.path(path_results_zanim_ln, "table_summary.rds"))
tab_mln <- readRDS(file = file.path(path_results_mln, "table_summary.rds"))

tab_mln$kl_zeta <- rep("", nrow(tab_mln))
tab_mln$coverage_95_zeta <- rep(NA_real_, nrow(tab_mln))

tab_mln <- tab_mln[, colnames(tab_zanim)]

# Append in list
list_tabs <- list(tab_zanim, tab_zanidm, tab_zanim_ln, tab_mln)

# Format numbers
for (i in seq_len(length(list_tabs))) {
  tab_cur <- list_tabs[[i]]
  # Bold best value
  cols <- c("kl_theta", "kl_vartheta", "kl_zeta", "frob_vartheta")
  cols <- if (i == 4) cols[-3] else cols
  for (h in cols) {
    min_h <- min(tab_cur[[h]], na.rm = TRUE)
    idx <- which(tab_cur[[h]] == min_h)
    tab_cur[[h]] <- sapply(tab_cur[[h]], function(x) {
      if (is.na(x)) return("")
      else return(formatC(x = x, format = "f", digits = 4))
    })
    tab_cur[[h]][idx] <- paste0("\\textbf{", tab_cur[[h]][idx], "}")
  }
  cols2 <- c("coverage_95_theta", "coverage_95_vartheta", "coverage_95_zeta")
  cols2 <- if (i == 4) cols2[-3L] else cols2
  # Same for the coverage columns
  for (h in cols2) {
    min_h <- min(abs(tab_cur[[h]] - 0.95), na.rm = TRUE)
    idx <- which(abs(tab_cur[[h]] - 0.95) == min_h)
    tab_cur[[h]] <- sapply(tab_cur[[h]], function(x) {
      if (is.na(x)) return("")
      else return(formatC(x = x, format = "f", digits = 4))
    })
    tab_cur[[h]][idx] <- paste0("\\textbf{", tab_cur[[h]][idx], "}")
  }
  list_tabs[[i]] <- tab_cur
}


models_label <- c("zanim_bart" = "ZANIM-BART",
                  "zanim_ln_bart" = "ZANIM-LN-BART",
                  "zanim_reg" = "ZANIM-reg",
                  "zanidm_reg" = "ZANIDM-reg",
                  "dm_reg" = "DM-reg",
                  "mult_bart" = "ML-BART",
                  "mult_ln_bart" = "MLN-BART",
                  "mult_ln_gp" = "MLN-GP")
tab <- do.call(rbind, list_tabs)
tab$dgp <- c(
  "\\multirow{7}{*}{ZANIM}", rep("", 6),
  "\\multirow{7}{*}{ZANIDM}", rep("", 6),
  "\\multirow{7}{*}{ZANIM-LN}", rep("", 6),
  "\\multirow{7}{*}{MLN}", rep("", 6)
)
tab$model <- models_label[tab$model]
tab <- tab[, c(
  "dgp", "model", "kl_theta", "coverage_95_theta", "kl_vartheta",
  "coverage_95_vartheta", "kl_zeta", "coverage_95_zeta", "time")]
colnames(tab) <- c(
  "$DGP$", "Model",
  "$\\operatorname{KL}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{KL}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{KL}\\left(\\bm{\\zeta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\zeta}\\right)$",
  "Time (sec)"
)

add_to_row <- list(pos = as.list(c(7, 14, 21)))
add_to_row$command <- rep("\\hdashline\n", 3L)
print(xtable::xtable(tab, digits = c(rep(0, 9), 1)),
      # file = file.path(path_res, "table.tex"),
      include.rownames = FALSE,  booktabs = TRUE, sanitize.text.function = force,
      add.to.row = add_to_row, size = "\\footnotesize")
