compute_pvalue <- function(dy, drep) {
  min(1, 2 * pmin(mean(drep <= dy), 1.0 - mean(drep <= dy)))
}
ppc_stat <- function(Y_obs, list_Y_ppc, stat_fun,
                     relevel_models = names(list_Y_ppc)) {
  # observed stat
  t_obs <- stat_fun(Y_obs)
  # compute replicated stats
  t_ppc <- lapply(seq_len(length(list_Y_ppc)), function(k) {
    cat("Computing t(y_ppc) for", names(list_Y_ppc)[k], "\n")
    apply(list_Y_ppc[[k]], 1, stat_fun)
  })
  # p-values
  pvals <- sapply(t_ppc, function(x) compute_pvalue(x, t_obs))
  # long data.frame
  df <- data.frame(x = unlist(t_ppc),
                   model = rep(names(list_Y_ppc),
                               each = dim(list_yppc[[1L]])[1L]))
  if (!is.null(relevel_models)) 
    df$model <- forcats::fct_relevel(df$model, relevel_models)
  list(pvalues = pvals, t_obs = t_obs, df = df)
}
