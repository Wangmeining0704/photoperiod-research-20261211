audit_data <- function(d) {
  out <- file.path("Results", "01_data_audit")
  make_dir(out)
  overview <- data.table(
    rows = nrow(d), candidate_sites = uniqueN(d$site),
    min_date = as.character(min(d$date)), max_date = as.character(max(d$date)),
    duplicate_rows = sum(d$duplicate_date),
    duplicate_site_dates = uniqueN(d[d$duplicate_date, paste(site, date)]),
    n_negative_GPP = sum(is.finite(d$GPP) & d$GPP < 0),
    n_negative_ET = sum(is.finite(d$ET) & d$ET < 0),
    has_QC_flags = any(grepl("_QC$", names(d)))
  )

  write_table(overview, file.path(out, "T01_overview.csv"))
  if (any(d$duplicate_date)) {
    write_table(d[d$duplicate_date, .(site, date, year, season_year,
                                      GPP, ET, source = if ("source" %in% names(d)) source else NA_character_)],
                file.path(out, "T02_duplicate_records.csv"))
  }

  write_table(d[, .(lat = first(lat), IGBP = first(IGBP),
                    n_years = uniqueN(year), start = as.character(min(date)),
                    end = as.character(max(date))), by = site],
              file.path(out, "T03_site_inventory.csv"))


  fields <- c(GPP = "GPP_use", ET = "ET_use", LAI = "LAI_use",
              Tavg = "Tavg_use", Rs = "Rs_use", VPD = "VPD_use",
              dayl = "dayl", PC = "PC")

  quality <- rbindlist(lapply(names(fields), function(nm) {
    values <- d[[fields[[nm]]]]
    data.table(variable = nm, n_records = length(values),
               n_usable = sum(is.finite(values)),
               usable_fraction = mean(is.finite(values)),
               p01 = qsafe(values, .01), median = medsafe(values),
               p99 = qsafe(values, .99))
  }))
  
  write_table(quality, file.path(out, "T05_variable_quality.csv"))
  cat("Data audit:", overview$rows, "rows;", overview$candidate_sites,
      "sites;", overview$duplicate_rows, "rows at duplicate site-dates.\n")
}
