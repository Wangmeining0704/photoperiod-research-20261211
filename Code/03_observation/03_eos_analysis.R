eos_one <- function(day, value, threshold = .20) {
  if (!length(day)) return(NA_real_)
  days <- max(day[is.finite(day)])
  if (!is.finite(days) || days < 350 || days > 366) return(NA_real_)
  x <- rep(NA_real_, days)
  idx <- is.finite(day) & is.finite(value) & day >= 1 & day <= days
  if (sum(idx) < 210) return(NA_real_)
  x[day[idx]] <- value[idx]
  if (sum(is.finite(x[210:350])) < 112) return(NA_real_)
  # Reject long gaps in the late growing season before interpolating.
  missing_late <- !is.finite(x[210:350])
  gaps <- rle(missing_late)
  if (any(gaps$values & gaps$lengths > 10L)) return(NA_real_)
  present <- which(is.finite(x))
  if (length(present) < 2L) return(NA_real_)
  yi <- approx(present, x[present], xout = seq_along(x), rule = 1)$y
  smooth <- frollmean(yi, n = 11L, align = "center", na.rm = TRUE)
  summer <- 145:min(245, days)
  winter <- c(15:60, min(345, days):min(355, days))
  if (sum(is.finite(smooth[summer])) < 60 ||
      sum(is.finite(smooth[winter])) < 35) return(NA_real_)
  peak_day <- summer[which.max(replace(smooth[summer],
                                         !is.finite(smooth[summer]), -Inf))]
  peak <- smooth[peak_day]
  baseline <- medsafe(smooth[winter])
  amplitude <- peak - baseline
  if (!is.finite(amplitude) || peak <= 0 ||
      amplitude < .25 * peak) return(NA_real_)
  cutoff <- baseline + threshold * amplitude
  begin <- max(peak_day + 10L, 215L)
  if (begin > 340L) return(NA_real_)

  for (day0 in begin:340L) {
    current <- smooth[day0:(day0 + 13L)]
    prior <- smooth[max(peak_day, day0 - 20L):(day0 - 1L)]
    if (all(is.finite(current)) && all(current <= cutoff) &&
        any(prior > cutoff, na.rm = TRUE))
      return(as.numeric(day0))
  }
  NA_real_
}

eos_analysis <- function(d) {
  out <- "Results/03_observation"
  x <- d[, .(
    EOS_GPP = eos_one(local_day, GPP_use, cfg$eos_threshold),
    EOS_ET  = eos_one(local_day, ET_use, cfg$eos_threshold),
    EOS_LAI = eos_one(local_day, LAI_use, cfg$eos_threshold)
  ), by = .(site, season_year)]
  x[, `:=`(
    delta_EOS_WC = EOS_ET - EOS_GPP,
    delta_EOS_LC = EOS_LAI - EOS_GPP
  )]
  x[, paired_EOS := is.finite(delta_EOS_WC)]
  write_table(x, file.path(out, "T07_eos_site_year.csv"))
  availability <- x[, .(
    n_screened_site_years = .N,
    n_screened_sites = uniqueN(site),
    n_eos_gpp = sum(is.finite(EOS_GPP)),
    n_eos_et = sum(is.finite(EOS_ET)),
    n_eos_lai = sum(is.finite(EOS_LAI)),
    n_paired = sum(paired_EOS),
    n_sites_with_paired_EOS = uniqueN(site[paired_EOS]),
    fraction_paired = mean(paired_EOS)
  )]
  write_table(availability, file.path(out, "T08_eos_success_rates.csv"))

  sensitivity <- rbindlist(lapply(c(.15, .25), function(thr) {
    z <- d[, .(
      EOS_GPP = eos_one(local_day, GPP_use, thr),
      EOS_ET = eos_one(local_day, ET_use, thr)
    ), by = .(site, season_year)]
    z[, `:=`(threshold = thr, delta_EOS_WC = EOS_ET - EOS_GPP)]
    z
  }))
  write_table(sensitivity, file.path(out, "T09_eos_threshold_sensitivity.csv"))
  sens_summary <- sensitivity[is.finite(delta_EOS_WC),
                              .(n_site_years = .N,
                                n_sites = uniqueN(site),
                                median_days = medsafe(delta_EOS_WC)),
                              by = threshold]
  write_table(sens_summary, file.path(out, "T09b_eos_sensitivity_summary.csv"))

  meta <- d[, .(lat = first(lat), IGBP = first(IGBP)), by = site]
  s <- x[paired_EOS == TRUE,
         .(delta_EOS_WC = medsafe(delta_EOS_WC), n_years = .N), by = site]
  s <- merge(s, meta, by = "site", all.x = TRUE)
  write_table(s, file.path(out, "T10_eos_site_level.csv"))
  if (nrow(s) < 3L) {
    message("F01c：可同时识别GPP和ET EOS的独立站点不足3个；保留识别率与原始表。")
    return(NULL)
  }
  ci <- bootstrap_median(s$delta_EOS_WC)
  stats <- data.table(
    metric = "delta_EOS_WC = EOS_ET - EOS_GPP",
    n_sites = nrow(s), n_site_years = sum(x$paired_EOS),
    n_screened_site_years = nrow(x),
    success_fraction = mean(x$paired_EOS),
    median_days = unname(ci["mid"]),
    CI95_lo = unname(ci["lo"]), CI95_hi = unname(ci["hi"]),
    fraction_sites_delta_EOS_gt_0 = mean(s$delta_EOS_WC > 0)
  )
  write_table(stats, file.path(out, "T11_eos_summary.csv"))

  summary_point <- data.table(
    label = "总体中位数及95%CI",
    mid = unname(ci["mid"]), low = unname(ci["lo"]), high = unname(ci["hi"])
  )
  p <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "#84929C", linewidth = .65) +
    geom_point(data = s, aes(x = delta_EOS_WC, y = "独立站点"),
               position = position_jitter(width = 0, height = .11, seed = 31),
               alpha = .55, size = 1.8, colour = cfg$colors["GPP"]) +
    geom_segment(data = summary_point,
                 aes(x = low, xend = high, y = label, yend = label),
                 colour = cfg$colors["ET"], linewidth = 1.0) +
    geom_point(data = summary_point, aes(x = mid, y = label),
               colour = cfg$colors["ET"], size = 3.1) +
    scale_y_discrete(limits = c("总体中位数及95%CI","独立站点")) +
    labs(
      title = "C  碳吸收季与水分损失季的结束时间错位",
      subtitle = sprintf(
        "有效站点%d个｜有效站点—年份%d个｜可识别比例%.1f%%",
        nrow(s), sum(x$paired_EOS), 100 * mean(x$paired_EOS)
      ),
      x = "ΔEOS = EOS_ET − EOS_GPP（天）",
      y = NULL,
      caption = paste0(
        "正值：ET结束晚于GPP；负值：ET结束更早。点为独立站点多年中位数。\n",
        "阈值：峰后季节振幅的20%，要求持续14天；识别失败样本未强制给值，见T08—T09。"
      )
    ) + paper_theme()

  save_plot(p, file.path(out, "F01c_eos_offset.png"), width = 9.9, height = 5.8)
  cat("F01c EOS：", nrow(s), "个独立站点；成功率",
      round(100*mean(x$paired_EOS), 1), "%。\n")
  list(plot = p, stats = stats)
}
