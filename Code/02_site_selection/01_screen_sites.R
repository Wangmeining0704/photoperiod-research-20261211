screen_sites <- function(d, outdir = "Results/02_site_selection") {
  core <- d[, .(
    lat = first(lat), IGBP = first(IGBP),
    n_dates = uniqueN(date), n_joint = uniqueN(date[is.finite(GPP_use) & is.finite(ET_use)]),
    n_sep_mar = uniqueN(date[local_month == 9L & is.finite(GPP_use) & is.finite(ET_use)]),
    n_nov_may = uniqueN(date[local_month == 11L & is.finite(GPP_use) & is.finite(ET_use)]),
    duplicate_dates = uniqueN(date[duplicate_date])),
    by = .(site, season_year)]

  years_start <- as.IDate(paste0(core$season_year, ifelse(core$lat < 0, "-07-01", "-01-01")))
  years_end <- as.IDate(paste0(core$season_year + 1L, ifelse(core$lat < 0, "-07-01", "-01-01")))
  core[, days_expected := as.integer(years_end - years_start)]
  core[, joint_coverage := n_joint / days_expected]
  cover <- toupper(trimws(as.character(core$IGBP)))
  unknown_cover <- is.na(cover) | !nzchar(cover) |
    cover %in% c("NA", "N/A", "UNK", "UNKNOWN", "NONE")
  invalid_cover <- unknown_cover | cover %in% c("WAT", "URB", "SNO")
  core[, eligible_core := abs(lat) >= cfg$lat_min &
         !invalid_cover &
         duplicate_dates == 0L & joint_coverage >= cfg$min_coverage &
         n_sep_mar >= cfg$min_window_days & n_nov_may >= cfg$min_window_days]
  core[, exclusion := fcase(
    duplicate_dates > 0L, "conflicting_duplicate_site_year",
    abs(lat) < cfg$lat_min, "outside_working_latitude_boundary",
    invalid_cover, "excluded_or_unknown_land_cover",
    joint_coverage < cfg$min_coverage, "insufficient_annual_joint_coverage",
    n_sep_mar < cfg$min_window_days | n_nov_may < cfg$min_window_days, "insufficient_autumn_coverage",
    default = "eligible"
  )]
  
  write_table(core, file.path(outdir, "T01_site_year_screen.csv"))
  write_table(core[core$eligible_core == TRUE],
              file.path(outdir, "T02_eligible_site_years.csv"))
  write_table(core[, .(site_years = .N, independent_sites = uniqueN(site)), by = exclusion],
              file.path(outdir, "T03_exclusion_summary.csv"))
  cat("Eligible:", sum(core$eligible_core), "site-years across",
      uniqueN(core[core$eligible_core == TRUE]$site), "sites.\n")
  core
}
