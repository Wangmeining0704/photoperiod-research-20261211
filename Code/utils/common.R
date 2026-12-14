# Shared I/O, statistics and figure style.
# All conclusions below use screened SITE-YEARS; uncertainty uses independent SITES.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

make_dir <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, file) {
  make_dir(dirname(file))
  if (is.null(x) || !ncol(x)) {
    writeLines("", file, useBytes = TRUE)
  } else {
    fwrite(x, file, na = "")
  }
  invisible(file)
}
qsafe <- function(x, p = .90) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  as.numeric(quantile(x, p, names = FALSE))
}
msafe <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}
medsafe <- function(x) {
  x <- as.numeric(x)
  x <- x[is.finite(x)]

  if (length(x) == 0L) {
    return(NA_real_)
  }

  as.numeric(stats::median(x))
}
bootstrap_median <- function(x, n = cfg$bootstrap_n, seed = 20261105L) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(lo = NA_real_, mid = NA_real_, hi = NA_real_))
  if (length(x) < 3L) return(c(lo = NA_real_, mid = median(x), hi = NA_real_))
  set.seed(seed)
  draws <- replicate(n, median(sample(x, length(x), replace = TRUE)))
  c(lo = unname(quantile(draws, .025)), mid = median(x),
    hi = unname(quantile(draws, .975)))
}

# Linux/SSH: use an installed Chinese font. No extra R font package required.
find_chinese_font <- function() {
  candidates <- c("Noto Sans CJK SC", "Source Han Sans SC", "WenQuanYi Micro Hei",
                  "Microsoft YaHei", "SimHei", "AR PL UMing CN")
  if (nzchar(Sys.which("fc-list"))) {
    available <- tryCatch(system2("fc-list", c(":lang=zh", "family"),
                                  stdout = TRUE, stderr = FALSE),
                          error = function(e) character())
    for (family in candidates)
      if (any(grepl(family, available, fixed = TRUE))) return(family)
  }
  warning("No Chinese font detected. Install fonts-noto-cjk on the server.")
  "sans"
}
CN_FONT <- find_chinese_font()

paper_theme <- function() {
  theme_bw(base_size = 12, base_family = CN_FONT) +
    theme(
      panel.border = element_blank(),
      axis.line = element_line(colour = "#344352", linewidth = .35),
      axis.text = element_text(colour = "#344352", size = 10),
      axis.title = element_text(colour = "#344352", size = 10.5),
      panel.grid.major = element_line(colour = "#E6ECF0", linewidth = .23),
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#F2F5F7", colour = NA),
      strip.text = element_text(colour = "#344352", face = "bold"),
      legend.position = "top",
      legend.title = element_blank(),
      legend.key = element_blank(),
      plot.title = element_text(colour = "#1D3446", size = 14, face = "bold",
                                margin = margin(b = 6)),
      plot.subtitle = element_text(colour = "#596977", size = 9.5,
                                   margin = margin(b = 9)),
      plot.caption = element_text(colour = "#637381", size = 8.5,
                                  hjust = 0, margin = margin(t = 10)),
      plot.margin = margin(13, 15, 12, 13)
    )
}

open_png <- function(file, width, height, dpi = 320) {
  make_dir(dirname(file))
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(filename = file, width = width, height = height,
                  units = "in", res = dpi, background = "white")
  } else if (capabilities("cairo")) {
    grDevices::png(filename = file, width = width, height = height,
                   units = "in", res = dpi, bg = "white", type = "cairo")
  } else {
    grDevices::png(filename = file, width = width, height = height,
                   units = "in", res = dpi, bg = "white")
  }
}
save_plot <- function(p, file, width = 10, height = 6) {
  open_png(file, width, height)
  on.exit(grDevices::dev.off(), add = TRUE)
  print(p)
  invisible(file)
}
save_panels <- function(plots, file, ncol = 2L, width = 12.6, height = 6.0) {
  plots <- Filter(function(x) inherits(x, "ggplot"), plots)
  if (!length(plots)) return(invisible(NULL))
  nrow <- as.integer(ceiling(length(plots) / ncol))
  open_png(file, width, height)
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol)))
  for (i in seq_along(plots)) {
    rr <- as.integer((i - 1L) %/% ncol) + 1L
    cc <- as.integer((i - 1L) %% ncol) + 1L
    grid::pushViewport(grid::viewport(layout.pos.row = rr, layout.pos.col = cc))
    grid::grid.draw(ggplotGrob(plots[[i]]))
    grid::popViewport()
  }
  grid::popViewport()
  invisible(file)
}
save_two_panels <- function(p1, p2, file, width = 12.5, height = 5.6) {
  save_panels(list(p1, p2), file, ncol = 2, width = width, height = height)
}
pct_label <- function(x) paste0(round(x * 100), "%")
pp_label  <- function(x) paste0(round(x * 100), "个百分点")

# Do not silently alter the original columns. *_use are QC-filtered fields only.
load_observations <- function() {
  if (!file.exists(cfg$data_file)) stop("找不到数据文件: ", cfg$data_file)
  d <- fread(cfg$data_file, showProgress = TRUE)
  required <- c("site", "date", "lat", "IGBP", "GPP", "ET", "LAI_glass",
                "Tavg", "Rs", "VPD", "dayl", "PC")
  missing_cols <- setdiff(required, names(d))
  if (length(missing_cols))
    stop("缺少必要字段: ", paste(missing_cols, collapse = ", "))
  num <- c("lat", "GPP", "ET", "LAI_glass", "Tavg", "Rs", "VPD", "dayl", "PC")
  for (j in num)
    if (!is.numeric(d[[j]]))
      set(d, j = j, value = suppressWarnings(as.numeric(d[[j]])))
  raw_date <- as.character(d$date)
  use_compact <- grepl("^[0-9]{8}$", raw_date)
  raw_date[use_compact] <- paste0(substr(raw_date[use_compact], 1, 4), "-",
                                  substr(raw_date[use_compact], 5, 6), "-",
                                  substr(raw_date[use_compact], 7, 8))
  d[, date := as.IDate(raw_date)]
  if (anyNA(d$date)) stop("date列无法正确解析")
  if (anyNA(d$lat)) stop("站点纬度包含缺失值")
  d[, `:=`(year = as.integer(format(date, "%Y")),
           month = as.integer(format(date, "%m")))]
  # NH: Jan-Dec; SH: Jul-Jun, so autumn is month 9-11 in BOTH cases.
  d[, season_year := fifelse(lat < 0 & month < 7L, year - 1L, year)]
  d[, local_month := fifelse(lat < 0, (month + 5L) %% 12L + 1L, month)]
  start <- as.IDate(paste0(d$season_year,
                            ifelse(d$lat < 0, "-07-01", "-01-01")))
  d[, local_day := as.integer(date - start) + 1L]
  d[, duplicate_date := duplicated(d, by = c("site", "date")) |
                          duplicated(d, by = c("site", "date"), fromLast = TRUE)]
  t <- d$Tavg[is.finite(d$Tavg) & d$Tavg > -900]
  if (length(t) && median(t) > 100)
    stop("Tavg很可能为K单位，请先确认温度单位并统一至摄氏度")
  d[, Tavg_use := fifelse(is.finite(Tavg) & Tavg > -90 & Tavg < 70, Tavg, NA_real_)]
  d[, GPP_use := fifelse(is.finite(GPP) & GPP >= 0, GPP, NA_real_)]
  d[, ET_use := fifelse(is.finite(ET) & ET >= 0, ET, NA_real_)]
  d[, LAI_use := fifelse(is.finite(LAI_glass) & LAI_glass >= 0, LAI_glass, NA_real_)]
  d[, Rs_use := fifelse(is.finite(Rs) & Rs >= 0, Rs, NA_real_)]
  d[, VPD_use := fifelse(is.finite(VPD) & VPD >= 0, VPD, NA_real_)]
  d
}
select_core <- function(d, screening) {
  ids <- screening[eligible_core == TRUE, .(site, season_year)]
  merge(d, ids, by = c("site", "season_year"), all = FALSE, sort = FALSE)
}
