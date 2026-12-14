matched_effects <- function(result) {
  p <- result$pairs
  q <- result$quality[status == "accepted"]
  out <- "Results/04_matching"
  if (!nrow(p) || !nrow(q)) {
    cat("F02：没有站点—年份同时通过4项环境平衡检查。\n")
    return(invisible(NULL))
  }

  year <- p[, .(
    spring_GPP_sum = sum(spring_GPP),
    autumn_GPP_sum = sum(autumn_GPP),
    spring_ET_sum = sum(spring_ET),
    autumn_ET_sum = sum(autumn_ET),
    n_pairs = .N
  ), by = .(site, season_year)]
  year[, `:=`(
    R_GPP = (autumn_GPP_sum - spring_GPP_sum) / spring_GPP_sum,
    R_ET = (autumn_ET_sum - spring_ET_sum) / spring_ET_sum
  )]
  year[, contrast := R_GPP - R_ET]
  year <- year[is.finite(R_GPP) & is.finite(R_ET)]
  write_table(year, file.path(out, "T04_matched_site_year.csv"))
  if (!nrow(year)) {
    cat("F02：匹配日期存在但没有可用的站点—年份比例估计。\n")
    return(invisible(NULL))
  }

  site <- year[, .(
    R_GPP = medsafe(R_GPP), R_ET = medsafe(R_ET),
    contrast = medsafe(contrast),
    n_years = .N, n_pairs = sum(n_pairs)
  ), by = site]
  write_table(site, file.path(out, "T05_matched_site_level.csv"))
  ci <- bootstrap_median(site$contrast)
  stats <- data.table(
    metric = "R_GPP - R_ET",
    n_sites = nrow(site), n_site_years = nrow(year),
    n_pairs = sum(year$n_pairs),
    median_contrast = unname(ci["mid"]),
    CI95_lo = unname(ci["lo"]), CI95_hi = unname(ci["hi"]),
    fraction_sites_contrast_lt_0 = mean(site$contrast < 0)
  )
  write_table(stats, file.path(out, "T06_matched_summary.csv"))
  vars <- c("Tavg_use", "Rs_use", "VPD_use", "LAI_use")
  balance <- rbindlist(lapply(vars, function(v) {
    data.table(
      site = q$site, season_year = q$season_year,
      covariate = sub("_use$", "", v),
      before = abs(q[[paste0("pre_", v)]]),
      after = abs(q[[paste0("post_", v)]])
    )
  }))
  write_table(balance, file.path(out, "T07_accepted_sample_balance.csv"))
  cat("Matched effects:", nrow(site), "sites;", nrow(year),
      "site-years;", sum(year$n_pairs), "pairs.\n")
  invisible(list(site = site, stats = stats))
}
