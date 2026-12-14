cfg <- list(
  data_file = file.path("Data", "raw", "Forcing_PMLV2_Global_D1_2000-2022_flux337_v20250111.csv"),
  lat_min = 30,               # working definition; confirm with supervisor
  min_coverage = .80,         # joint GPP-ET days in the local seasonal year
  min_window_days = 18,       # paired days in each autumn comparison month
  min_peak_fraction = .10,    # exclude unstable, near-zero relative denominators
  min_curve_site_year_days = 150,
  min_curve_bin_days = 4,
  min_curve_sites = 5,
  eos_threshold = .20,        # after-peak amplitude threshold, 14-day persistence
  correlation_window = 21,   # 21-day moving correlation in local autumn
  correlation_min_days = 15,
  correlation_min_windows = 12,
  match_caliper_sd = .50,
  match_max_smd = .10,
  min_matched_pairs = 8,
  bootstrap_n = 999,
  curve_bootstrap_n = 399,
  colors = c(GPP = "#176C7A", ET = "#BC6541", LAI = "#8A78A5")
)


server_forcing <- "/mnt/z/Researches/ET_ModelDev/data-raw/Forcing_PMLV2_Global_D1_2000-2022_flux337_v20250111.csv"
cfg$data_file <- Sys.getenv("PML_FORCING", if (file.exists(cfg$data_file)) cfg$data_file else server_forcing)
