autumn_decline <- function(d) {
  out <- "Results/03_observation"
  x <- d[local_month %in% c(9L, 11L)]
  windows <- x[, {
    ok <- is.finite(GPP_use) & is.finite(ET_use)
    .(n_paired = sum(ok),
      GPP_mean = if (any(ok)) mean(GPP_use[ok]) else NA_real_,
      ET_mean = if (any(ok)) mean(ET_use[ok]) else NA_real_,
      LAI_mean = medsafe(LAI_use))
  }, by = .(site, season_year, local_month)]

  if (!nrow(windows)) return(NULL)
  w <- dcast(windows, site + season_year ~ local_month,
             value.var = c("n_paired", "GPP_mean", "ET_mean", "LAI_mean"))
  peaks <- d[, .(lat = first(lat), IGBP = first(IGBP),
                 GPP_p90 = qsafe(GPP_use), ET_p90 = qsafe(ET_use)),
             by = .(site, season_year)]
  w <- merge(w, peaks, by = c("site", "season_year"))
  w[, good := is.finite(n_paired_9) & is.finite(n_paired_11) &
           n_paired_9 >= cfg$min_window_days &
           n_paired_11 >= cfg$min_window_days &
           is.finite(GPP_mean_9) & is.finite(ET_mean_9) &
           is.finite(GPP_p90) & is.finite(ET_p90) &
           GPP_p90 > 0 & ET_p90 > 0 &
           GPP_mean_9 > cfg$min_peak_fraction * GPP_p90 &
           ET_mean_9 > cfg$min_peak_fraction * ET_p90]
  write_table(w, file.path(out, "T03_autumn_window_qc.csv"))
  w <- w[good == TRUE]
  if (!nrow(w)) {
    cat("F01b：没有足够的初秋/晚秋共同有效记录，跳过。\n")
    return(NULL)
  }

  w[, `:=`(
    D_GPP = (GPP_mean_9 - GPP_mean_11) / GPP_mean_9,
    D_ET  = (ET_mean_9  - ET_mean_11)  / ET_mean_9
  )]
  w[, I_D := D_GPP - D_ET]
  w[, D_LAI := (LAI_mean_9 - LAI_mean_11) / LAI_mean_9]
  w[!is.finite(D_LAI), D_LAI := NA_real_]
  write_table(w[, .(site, season_year, lat, IGBP, D_GPP, D_ET, D_LAI,
                    I_D, n_early = n_paired_9, n_late = n_paired_11)],
              file.path(out, "T04_autumn_decline_site_year.csv"))

  # One entry per site, regardless of how many years each site has.
  s <- w[, .(lat = first(lat), IGBP = first(IGBP),
             D_GPP = medsafe(D_GPP), D_ET = medsafe(D_ET),
             I_D = medsafe(I_D), n_years = .N), by = site]
  write_table(s, file.path(out, "T05_autumn_decline_site_level.csv"))
  ci <- bootstrap_median(s$I_D)
  stats <- data.table(
    metric = "I_D = D_GPP - D_ET",
    n_sites = nrow(s), n_site_years = nrow(w),
    median_I_D = unname(ci["mid"]),
    CI95_lo = unname(ci["lo"]), CI95_hi = unname(ci["hi"]),
    fraction_sites_I_D_gt_0 = mean(s$I_D > 0)
  )
  write_table(stats, file.path(out, "T06_autumn_decline_summary.csv"))
  if (nrow(s) < 3L) {
    message("F01b：独立有效站点少于3个，保留表格而不出总体图。")
    return(NULL)
  }

  lim <- range(c(s$D_GPP, s$D_ET, 0), finite = TRUE)
  lim <- lim + c(-1, 1) * max(.04, diff(lim) * .05)
  p1 <- ggplot(s, aes(x = D_ET, y = D_GPP)) +
    geom_abline(intercept = 0, slope = 1, colour = "#82929E",
                linewidth = .7, linetype = "dashed") +
    geom_point(colour = cfg$colors["GPP"], alpha = .65, size = 2.0) +
    coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
    scale_x_continuous(labels = pct_label) +
    scale_y_continuous(labels = pct_label) +
    labs(
      title = "B1  GPP与ET的秋季相对下降",
      subtitle = sprintf("%d个独立站点｜%d个有效站点—年份", nrow(s), nrow(w)),
      x = "ET相对下降 D_ET", y = "GPP相对下降 D_GPP",
      caption = "每点代表一站点的多年中位数；位于1∶1线上方表示GPP相对下降较强。"
    ) + paper_theme()

  summary_point <- data.table(
    label = "总体中位数及95%CI",
    mid = unname(ci["mid"]), low = unname(ci["lo"]), high = unname(ci["hi"])
  )
  p2 <- ggplot() +
    geom_vline(xintercept = 0, colour = "#86949D",
               linewidth = .65, linetype = "dashed") +
    geom_point(data = s, aes(x = I_D, y = "独立站点"),
               position = position_jitter(width = 0, height = .11, seed = 28),
               colour = cfg$colors["GPP"], alpha = .46, size = 1.8) +
    geom_segment(data = summary_point,
                 aes(x = low, xend = high, y = label, yend = label),
                 linewidth = 1.0, colour = cfg$colors["ET"]) +
    geom_point(data = summary_point, aes(x = mid, y = label),
               colour = cfg$colors["ET"], size = 3.1) +
    scale_y_discrete(limits = c("总体中位数及95%CI", "独立站点")) +
    scale_x_continuous(labels = function(x) round(x*100)) +
    labs(
      title = "B2  秋季下降非对称指标 I_D",
      subtitle = sprintf("I_D = D_GPP - D_ET｜%d个站点", nrow(s)),
      x = "下降幅度差（百分点）", y = NULL,
      caption = "正值：GPP下降更强；负值：ET下降更强。横线为站点Bootstrap 95%置信区间。"
    ) + paper_theme()

  save_two_panels(p1, p2, file.path(out, "F01b_autumn_decline.png"),
                  width = 12.7, height = 5.7)
  cat("F01b秋季下降：", nrow(s), "个独立站点；I_D中位数=",
      signif(ci["mid"], 3), "\n")
  list(scatter_plot = p1, summary_plot = p2, stats = stats)
}
