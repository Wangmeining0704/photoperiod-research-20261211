seasonal_trajectories <- function(d) {
  out <- "Results/03_observation"
  make_dir(out)

  # Paired dates for the carbon-water comparison; LAI is structural reference only.
  both <- d[is.finite(GPP_use) & is.finite(ET_use)]
  long <- rbindlist(list(
    both[, .(site, season_year, local_day, variable = "GPP", value = GPP_use)],
    both[, .(site, season_year, local_day, variable = "ET", value = ET_use)],
    d[is.finite(LAI_use),
      .(site, season_year, local_day, variable = "LAI", value = LAI_use)]
  ), use.names = TRUE)

  if (!nrow(long)) {
    message("F01a：没有可用的GPP/ET/LAI观测，跳过。")
    return(NULL)
  }
  peaks <- long[, .(p90 = qsafe(value, .90), n_valid = sum(is.finite(value))),
                by = .(site, season_year, variable)]
  peaks[, accepted := is.finite(p90) & p90 > 0 &
         n_valid >= cfg$min_curve_site_year_days]
  write_table(peaks, file.path(out, "T01_trajectory_site_year_qc.csv"))

  long <- merge(long, peaks[accepted == TRUE,
                           .(site, season_year, variable, p90)],
                by = c("site", "season_year", "variable"), all = FALSE)
  if (!nrow(long)) {
    message("F01a：符合完整性要求的站点—年份不足，跳过。")
    return(NULL)
  }
  long[, normalized := value / p90]
  # 0-36: the last bin is a partial 5/6-day bin, included only if sufficient days.
  long[, bin := pmin(36L, (local_day - 1L) %/% 10L)]
  sy_bin <- long[, .(value = medsafe(normalized), n_days = .N),
                 by = .(site, season_year, variable, bin)]
  sy_bin <- sy_bin[n_days >= cfg$min_curve_bin_days & is.finite(value)]
  write_table(sy_bin, file.path(out, "T02a_trajectory_site_year_bins.csv"))
  if (!nrow(sy_bin)) return(NULL)

  # Years with longer records do not carry extra weight at the GLOBAL level.
  site_bin <- sy_bin[, .(value = medsafe(value), n_years = .N),
                     by = .(site, variable, bin)]
  write_table(site_bin, file.path(out, "T02b_trajectory_site_bins.csv"))

  # Bootstrap across INDEPENDENT SITES, never across serially correlated daily rows.
  curves <- site_bin[, {
    ci <- bootstrap_median(value, n = cfg$curve_bootstrap_n,
                            seed = 20261105L + 100L * match(variable[1], c("GPP","ET","LAI")) + bin[1])
    .(median = unname(ci["mid"]), CI95_lo = unname(ci["lo"]),
      CI95_hi = unname(ci["hi"]), n_sites = .N,
      n_site_years = sum(n_years))
  }, by = .(variable, bin)]
  write_table(curves, file.path(out, "T02_global_seasonal_curves.csv"))
  curves <- curves[n_sites >= cfg$min_curve_sites]
  if (!nrow(curves)) {
    message("F01a：各时间段没有足够独立站点，跳过绘图；统计表已保存。")
    return(NULL)
  }

  curves[, day := bin * 10L + 5L]
  curves[, variable := factor(variable, levels = c("GPP", "ET", "LAI"))]
  counts <- peaks[accepted == TRUE,
                  .(site_years = .N, independent_sites = uniqueN(site)),
                  by = variable]
  write_table(counts, file.path(out, "T02c_global_trajectory_samples.csv"))
  gpp_n <- if ("GPP" %in% counts$variable)
    counts[variable == "GPP", independent_sites] else 0L
  lai_n <- if ("LAI" %in% counts$variable)
    counts[variable == "LAI", independent_sites] else 0L

  p <- ggplot(curves, aes(x = day, y = median, colour = variable,
                          fill = variable, group = variable)) +
    annotate("rect", xmin = 244, xmax = 335, ymin = -Inf, ymax = Inf,
             fill = "#D2DCE2", alpha = .27) +
    geom_ribbon(aes(ymin = CI95_lo, ymax = CI95_hi),
                alpha = .16, colour = NA, na.rm = TRUE) +
    geom_line(linewidth = 1.0, lineend = "round") +
    scale_colour_manual(
      values = cfg$colors,
      breaks = c("GPP","ET","LAI"),
      labels = c("碳吸收 GPP","蒸散发 ET","叶面积 LAI")) +
    scale_fill_manual(
      values = cfg$colors,
      breaks = c("GPP","ET","LAI"),
      labels = c("碳吸收 GPP","蒸散发 ET","叶面积 LAI")) +
    scale_x_continuous(breaks = c(15,46,74,105,135,166,196,227,258,288,319,349),
                       labels = paste0(1:12, "月"), limits = c(1, 366), expand = c(0,0)) +
    labs(
      title = "A  中高纬生态系统碳吸收、蒸散发与叶面积的总体季节变化",
      subtitle = sprintf("所有合格站点等权汇总｜GPP/ET：%d站；LAI：%d站", gpp_n, lai_n),
      x = "当地季节月份（北半球从1月起，南半球从7月起）",
      y = "相对值（除以各站点—年份的第90百分位）",
      caption = paste0(
        "实线：跨站点中位数；色带：站点Bootstrap 95%置信区间；灰带：当地秋季（第9—11月）。\n",
        "每个站点权重相同；每日有效站点数随时间变化，见T02。ET冬季基线不强制为零。"
      )
    ) + paper_theme() +
    theme(legend.position = "top")

  save_plot(p, file.path(out, "F01a_seasonal_trajectories.png"),
            width = 11.8, height = 6.6)
  cat("F01a总体季节曲线：", gpp_n, "个GPP/ET站点；", lai_n, "个LAI站点。\n")
  list(plot = p, counts = counts, curves = curves)
}
