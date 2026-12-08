NDPOST <- 5000L
NSKIP <- 5000L
MODELS_SPECS <- list(
  mult_bart = list(model = "mult_bart", ndpost = NDPOST, nskip = NSKIP,
                   ntrees_theta = 100L),
  mult_ln_bart = list(model = "mult_ln_bart", ndpost = NDPOST, nskip = NSKIP,
                      ntrees_theta = 100L, covariance_type = "fa_mgp"),
  zanim_bart = list(model = "zanim_bart",
                    ndpost = NDPOST, nskip = NSKIP, ntrees_theta = 100L,
                    ntrees_zeta = 100L),
  zanim_ln_bart = list(model = "zanim_ln_bart",
                       ndpost = NDPOST, nskip = NSKIP, ntrees_theta = 100L,
                       ntrees_zeta = 100L, covariance_type = "fa_mgp"),
  zanidm_reg = list(model = "zanidm_reg", ndpost = NDPOST, nskip = NSKIP),
  zanidm_sp = list(model = "zanidm_reg", ndpost = NDPOST, nskip = NSKIP),
  dm_reg = list(model = "dm_reg", ndpost = NDPOST, nskip = NSKIP),
  mult_gp_sq_exp = list(model = "mult_gp_sq_exp", ndpost = NDPOST)
)
LEN_MODELS <- length(MODELS_SPECS)
