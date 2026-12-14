source("Code/project/observation_config.R")
source("Code/utils/common.R")
source("Code/01_data_audit/01_data_audit.R")
source("Code/01_data_audit/02_check_photoperiod.R")
source("Code/02_site_selection/01_screen_sites.R")
source("Code/03_observation/01_seasonal_trajectories.R")
source("Code/03_observation/02_autumn_decline.R")
source("Code/03_observation/03_eos_analysis.R")
source("Code/03_observation/04_dynamic_coupling.R")

d <- load_observations()
audit_data(d)
check_photoperiod(d)
screening <- screen_sites(d)
core <- select_core(d, screening)
if (!nrow(core))
  stop("筛选后没有符合要求的站点—年份，请先检查 Results/02_site_selection/")

make_dir("Results/03_observation")

old_tables <- c("T01_representative_sites.csv",
                "T01_representative_candidates.csv",
                "T02_seasonal_curves.csv")
for (name in old_tables) {
  old <- file.path("Results/03_observation", name)
  if (file.exists(old)) {
    archive <- "archive/representative_site_outputs"
    make_dir(archive)
    file.copy(old, file.path(archive, name), overwrite = TRUE)
    file.remove(old)
  }
}
curves  <- seasonal_trajectories(core)
decline <- autumn_decline(core)
eos     <- eos_analysis(core)
dynamic <- dynamic_coupling(core)

plots <- list(
  if (!is.null(curves)) curves$plot else NULL,
  if (!is.null(decline)) decline$summary_plot else NULL,
  if (!is.null(eos)) eos$plot else NULL,
  if (!is.null(dynamic)) dynamic$plot else NULL
)
if (all(vapply(plots, function(p) inherits(p, "ggplot"), logical(1)))) {
  save_panels(plots, "Results/03_observation/F01_all_sites_summary.png",
              ncol = 2L, width = 14.2, height = 11.1)
} else {
  message("部分指标有效站点不足，未生成四联图。已生成的单图与数据表仍可检查。")
}
cat("观测分析完成：Results/03_observation/ （图件均为PNG）\n")
