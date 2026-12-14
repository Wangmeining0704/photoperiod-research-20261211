dynamic_one_site_year <- function(x) {
  site_id <- x$site[1]
  yr <- x$season_year[1]
  daily <- merge(
    data.table(local_day = seq(min(x$local_day), max(x$local_day))),
    x[, .(local_day, GPP_use, ET_use)], by = "local_day",
    all.x = TRUE, sort = TRUE
  )
  n <- nrow(daily)
  r <- rep(NA_real_, n)
  half <- as.integer(cfg$correlation_window %/% 2L)
  if (n >= cfg$correlation_window) {
    for (i in (half + 1L):(n - half)) {
      ii <- (i - half):(i + half)
      a <- daily$GPP_use[ii]
      b <- daily$ET_use[ii]
      good <- is.finite(a) & is.finite(b)
      if (sum(good) >= cfg$correlation_min_days &&
          sd(a[good]) > 0 && sd(b[good]) > 0) {
        r[i] <- cor(a[good], b[good], method = "pearson")
      }
    }
  }
  data.table(
    site = site_id, season_year = yr,
    r_median = medsafe(r),
    n_joint_autumn_days = sum(is.finite(daily$GPP_use) & is.finite(daily$ET_use)),
    n_valid_windows = sum(is.finite(r)),
    accepted = sum(is.finite(r)) >= cfg$correlation_min_windows
  )
}

dynamic_coupling <- function(d) {
  out <- "Results/03_observation"
  autumn <- d[local_month %in% 9:11]
  if (!nrow(autumn)) return(NULL)
  groups <- split(autumn, by = c("site", "season_year"),
                  keep.by = TRUE, sorted = TRUE)
  years <- rbindlist(lapply(groups, dynamic_one_site_year))
  years[accepted == FALSE, r_median := NA_real_]
  write_table(years, file.path(out, "T12_dynamic_correlation_site_year.csv"))

  s <- years[accepted == TRUE & is.finite(r_median),
             .(r = medsafe(r_median), n_years = .N), by = site]
  meta <- d[, .(lat = first(lat), IGBP = first(IGBP)), by = site]
  s <- merge(s, meta, by = "site", all.x = TRUE)
  write_table(s, file.path(out, "T13_dynamic_correlation_site.csv"))
  if (nrow(s) < 3L) {
    message("F01d：秋季21天滑动相关的有效独立站点不足3个；仅保存样本表。")
    return(NULL)
  }
  ci <- bootstrap_median(s$r)
  stats <- data.table(
    metric = "median 21-day moving Pearson r(GPP, ET)",
    n_sites = nrow(s), n_site_years = sum(years$accepted),
    n_screened_site_years = nrow(years),
    success_fraction = mean(years$accepted),
    median_r = unname(ci["mid"]),
    CI95_lo = unname(ci["lo"]), CI95_hi = unname(ci["hi"])
  )
  write_table(stats, file.path(out, "T14_dynamic_correlation_summary.csv"))

  sumpt <- data.table(
    label = "总体中位数及95%CI",
    mid = unname(ci["mid"]), lo = unname(ci["lo"]), hi = unname(ci["hi"])
  )
  p <- ggplot() +
    geom_vline(xintercept = 0, colour = "#81919B",
               linetype = "dashed", linewidth = .65) +
    geom_point(data = s, aes(x = r, y = "独立站点"),
               position = position_jitter(width = 0, height = .11, seed = 38),
               alpha = .52, colour = cfg$colors["GPP"], size = 1.8) +
    geom_segment(data = sumpt,
                 aes(x = lo, xend = hi, y = label, yend = label),
                 colour = cfg$colors["ET"], linewidth = 1.0) +
    geom_point(data = sumpt, aes(x = mid, y = label),
               colour = cfg$colors["ET"], size = 3.1) +
    scale_x_continuous(limits = c(-1,1), breaks = seq(-1,1,.25)) +
    scale_y_discrete(limits = c("总体中位数及95%CI","独立站点")) +
    labs(
      title = "D  秋季GPP与ET的短期动态协变",
      subtitle = sprintf("21天滑动Pearson相关｜%d个独立站点，%d个站点—年份",
                         nrow(s), sum(years$accepted)),
      x = "秋季滑动相关系数 r", y = NULL,
      caption = paste0(
        "每个窗口至少15个共同有效日；先取窗口中位数，再取站点多年中位数。\n",
        "r衡量局部协变，不代表EOS同步，也不能独立证明光周期效应。"
      )
    ) + paper_theme()

  save_plot(p, file.path(out, "F01d_autumn_dynamic_coupling.png"),
            width = 9.9, height = 5.8)
  cat("F01d滑动相关：", nrow(s), "个独立站点；r中位数=",
      signif(ci["mid"],3), "\n")
  list(plot = p, stats = stats)
}
