rm(list = ls())

# Paths
path_local <- "./simulations/scenario_1"
path_results_zanim <- file.path(path_local, "results_sim_zanim")
path_results_zanidm <- file.path(path_local, "results_sim_zanidm")
path_results_zanim_ln <- file.path(path_local, "results_sim_zanim_ln")
path_results_mln <- file.path(path_local, "results_sim_mln")

# Import results
list_tab_zanim <- readRDS(file = file.path(path_results_zanim, "list_tab.rds"))
list_tab_zanidm <- readRDS(file = file.path(path_results_zanidm, "list_tab.rds"))
list_tab_zanim_ln <- readRDS(file = file.path(path_results_zanim_ln, "list_tab.rds"))
list_tab_mln <- readRDS(file = file.path(path_results_mln, "list_tab.rds"))

# Summarise across the replicates
summarise_across_replicates <- function(list_tab, fun = mean) {
  do.call(rbind, list_tab) |>
    dplyr::group_by(model) |>
    dplyr::summarise(dplyr::across(kl_theta:time, fun))
}
tab_zanim <- summarise_across_replicates(list_tab = list_tab_zanim)
tab_zanidm <- summarise_across_replicates(list_tab = list_tab_zanidm)
tab_zanim_ln <- summarise_across_replicates(list_tab = list_tab_zanim_ln)
tab_mln <- summarise_across_replicates(list_tab = list_tab_mln)

# Compute the standard deviation, which is a measure of variability
tab_sd_zanim <- summarise_across_replicates(list_tab = list_tab_zanim, fun = stats::sd)
tab_sd_zanidm <- summarise_across_replicates(list_tab = list_tab_zanidm, fun = stats::sd)
tab_sd_zanim_ln <- summarise_across_replicates(list_tab = list_tab_zanim_ln, fun = stats::sd)
tab_sd_mln <- summarise_across_replicates(list_tab = list_tab_mln, fun = stats::sd)

# Make sure all tables have the same columns in the same order
tab_mln$kl_zeta <- rep("", nrow(tab_mln))
tab_mln$f1 <- rep("", nrow(tab_mln))
tab_mln$coverage_95_zeta <- rep(NA_real_, nrow(tab_mln))
tab_mln <- tab_mln[, colnames(tab_zanim)]
tab_zanim_ln <- tab_zanim_ln[, colnames(tab_zanim)]
tab_zanidm <- tab_zanidm[, colnames(tab_zanim)]
# Setting \vartheta metrics under ML-BART as NA
tab_zanim$js_vartheta[which(tab_zanim$model == "mult_bart")] <- NA_real_
tab_zanim$coverage_95_vartheta[which(tab_zanim$model == "mult_bart")] <- NA_real_
tab_zanim_ln$js_vartheta[which(tab_zanim_ln$model == "mult_bart")] <- NA_real_
tab_zanim_ln$coverage_95_vartheta[which(tab_zanim_ln$model == "mult_bart")] <- NA_real_
tab_zanidm$js_vartheta[which(tab_zanidm$model == "mult_bart")] <- NA_real_
tab_zanidm$coverage_95_vartheta[which(tab_zanidm$model == "mult_bart")] <- NA_real_
tab_mln$js_vartheta[which(tab_mln$model == "mult_bart")] <- NA_real_
tab_mln$coverage_95_vartheta[which(tab_mln$model == "mult_bart")] <- NA_real_

tab_sd_zanim$js_vartheta[which(tab_sd_zanim$model == "mult_bart")] <- NA_real_
tab_sd_zanim$coverage_95_vartheta[which(tab_sd_zanim$model == "mult_bart")] <- NA_real_
tab_sd_zanim_ln$js_vartheta[which(tab_sd_zanim_ln$model == "mult_bart")] <- NA_real_
tab_sd_zanim_ln$coverage_95_vartheta[which(tab_sd_zanim_ln$model == "mult_bart")] <- NA_real_
tab_sd_zanidm$js_vartheta[which(tab_sd_zanidm$model == "mult_bart")] <- NA_real_
tab_sd_zanidm$coverage_95_vartheta[which(tab_sd_zanidm$model == "mult_bart")] <- NA_real_
tab_sd_mln$js_vartheta[which(tab_sd_mln$model == "mult_bart")] <- NA_real_
tab_sd_mln$coverage_95_vartheta[which(tab_sd_mln$model == "mult_bart")] <- NA_real_

# Append in list
list_tabs <- list(tab_zanim, tab_zanidm, tab_zanim_ln, tab_mln)
list_tabs_sd <- list(tab_sd_zanim, tab_sd_zanidm, tab_sd_zanim_ln, tab_sd_mln)

order_rows <- c("zanim_bart", "zanim_ln_bart", "zanidm_sp", "zanidm_reg",
                "mult_bart", "mult_ln_bart",
                "mult_ln_gp", "dm_reg")

# Format numbers
for (i in seq_len(length(list_tabs))) {
  tab_cur <- list_tabs[[i]]
  tab_cur_sd <- list_tabs_sd[[i]]

  # Bold best value
  cols <- c("kl_theta", "js_vartheta", "kl_zeta")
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
  # F1 score
  if (i < 4L) {
    max_f1 <- max(tab_cur$f1, na.rm = TRUE)
    idx <- which(tab_cur$f1 == max_f1)
    tab_cur$f1 <- sapply(tab_cur$f1, function(x) {
      if (is.na(x)) return("")
      else return(formatC(x = x, format = "f", digits = 4))
    })
    tab_cur$f1[idx] <- paste0("\\textbf{", tab_cur$f1[idx], "}")
  }

  # Add the standard deviation in parenthesis
  if (TRUE) {
    cols <- c("kl_theta", "js_vartheta", "kl_zeta",
              "coverage_95_theta", "coverage_95_vartheta", "coverage_95_zeta",
              "f1")
    cols <- if (i == 4) cols[-c(3, 6, 7)] else cols
    for (h in cols) {
      tab_cur[[h]] <- sapply(seq_len(nrow(tab_cur)), function(k) {
        sprintf("%s (%.4f)", tab_cur[[h]][k], tab_cur_sd[[h]][k])
      })
    }
  }
  list_tabs[[i]] <- tab_cur[match(order_rows, tab_cur$model), ]
}

# Formating labels
models_label <- c("zanim_bart" = "ZANIM-BART",
                  "zanim_ln_bart" = "ZANIM-LN-BART",
                  "zanim_reg" = "ZANIM-reg",
                  "zanidm_reg" = "ZANIDM-reg",
                  "zanidm_sp" = "ZANIDM-sp",
                  "dm_reg" = "DM-reg",
                  "mult_bart" = "ML-BART",
                  "mult_ln_bart" = "MLN-BART",
                  "mult_ln_gp" = "MLN-GP")
tab <- do.call(rbind, list_tabs)
tab$dgp <- c(
  "\\multirow{8}{*}{ZANIM}", rep("", 7),
  "\\multirow{8}{*}{ZANIDM}", rep("", 7),
  "\\multirow{8}{*}{ZANIM-LN}", rep("", 7),
  "\\multirow{8}{*}{MLN}", rep("", 7)
)
tab$model <- models_label[tab$model]
tab <- tab[, c(
  "dgp", "model", "kl_theta", "coverage_95_theta", "js_vartheta",
  "coverage_95_vartheta", "kl_zeta", "coverage_95_zeta", "f1", "time")]
colnames(tab) <- c(
  "$DGP$", "Model",
  "$\\operatorname{KL}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\theta}\\right)$",
  "$\\operatorname{JS}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\vartheta}\\right)$",
  "$\\operatorname{KL}\\left(\\bm{\\zeta}\\right)$",
  "$\\operatorname{CP}\\left(\\bm{\\zeta}\\right)$",
  "$\\operatorname{F}_1$",
  "Time (sec)"
)

add_to_row <- list(pos = as.list(c(8, 16, 24)))
add_to_row$command <- rep("\\hdashline\n", 3L)
print(xtable::xtable(tab, digits = c(rep(0, 10), 1)),
      # file = file.path(path_res, "table.tex"),
      include.rownames = FALSE,  booktabs = TRUE, sanitize.text.function = force,
      add.to.row = add_to_row, size = "\\footnotesize")
