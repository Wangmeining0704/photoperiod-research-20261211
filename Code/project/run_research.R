args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args)) args[1] else "all"
stopifnot(stage %in% c("all","observations","matching","experiments","prepare","model","analyze"))
source("Code/project/model_config.R")
source("Code/utils/common.R")

run_observations <- function() {
  source("Code/project/run_observation.R", local=.GlobalEnv)
  source("Code/03_observation/05_vegetation_type_asymmetry.R", local=.GlobalEnv)
}
run_matching <- function() {
  source("Code/project/run_matching.R", local=.GlobalEnv)
  source("Code/04_matching/03_plot_matched_seasonal_response.R", local=.GlobalEnv)
}
prepare <- function() {
  path <- file.path(model_cfg$out, "settings.csv")
  if (!file.exists(path)) {
    source("Code/05_pmlv2_model/01_prepare_model_forcing.R", local=.GlobalEnv)
  } else {
    st <- fread(path)
    stopifnot(file.exists(cfg$data_file),
      st$config_md5 == unname(tools::md5sum("Code/project/model_config.R")),
      st$observation_config_md5 == unname(tools::md5sum("Code/project/observation_config.R")),
      st$forcing_md5 == unname(tools::md5sum(cfg$data_file)))
    message("Reusing identical prepared model input.")
  }
}
run_model <- function() {
  if (!nzchar(Sys.which("julia"))) stop("Activate the existing Julia environment.")
  code <- system2("julia", c("--project=SPAC.jl",
    "Code/05_pmlv2_model/02_run_photoperiod_experiments.jl"))
  if (code != 0L) stop("Model batch incomplete; see T04_model_run_status.csv.")
}
analyze <- function() {
  unlink(file.path(model_cfg$mechanism,"experiment_id.txt"))
  source("Code/05_pmlv2_model/03_evaluate_model_experiments.R",local=.GlobalEnv)
  source("Code/06_signal_propagation/01_analyze_signal_propagation.R",local=.GlobalEnv)
  writeLines(capture.output(sessionInfo()),file.path(model_cfg$out,"R_session_info.txt"))
}
if (stage == "all") {
  run_observations(); run_matching(); prepare(); run_model(); analyze()
} else if (stage == "experiments") {
  prepare(); run_model(); analyze()
} else if (stage == "observations") {
  run_observations()
} else if (stage == "matching") {
  run_matching()
} else if (stage == "prepare") {
  prepare()
} else if (stage == "model") {
  prepare(); run_model()
} else if (stage == "analyze") {
  prepare(); analyze()
}
