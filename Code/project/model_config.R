source("Code/project/observation_config.R")
model_cfg <- list(
  out = "Results/05_pmlv2_model",
  mechanism = "Results/06_signal_propagation",
  k_M1 = 2, k_M2 = 1,         # section 5, M2 is a preset sensitivity experiment
  history_days = 32L,         # provisional D1 window, confirm with supervisor
  min_days = 180L, min_years = 3L, min_autumn_month = 18L,
  maxn = 1000L, seed = 20261208L,
  rn_clip = TRUE,
  min_autumn_days = 45L, min_active_days = 20L, min_delta_GPP = .005
)
stopifnot(model_cfg$k_M1==2,model_cfg$k_M2>0,model_cfg$k_M2<=5,
          model_cfg$k_M2!=model_cfg$k_M1)
