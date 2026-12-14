suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
if (packageVersion("ggplot2") < "3.4.0") stop("ggplot2 >= 3.4.0 is required.")
self <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(self) == 1L) invisible(parse(file = substring(self, 8L)))
setDTthreads(1L)
args <- commandArgs(TRUE)
arg <- function(k, default = "") {
  x <- args[startsWith(args, paste0("--", k, "="))]
  stopifnot(length(x) <= 1L)
  if (length(x)) substring(x, nchar(k) + 4L) else default
}
ratio_min <- as.numeric(arg("ratio-min", "1")) # percentage points
stopifnot(is.finite(ratio_min), ratio_min > 0)
B <- 4000L
md <- "Results/05_pmlv2_model"
up <- md
out <- "Results/06_signal_propagation"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
read_dt <- function(path, cols = character()) {
  x <- fread(path)
  if (!all(cols %in% names(x))) stop("Missing columns in ", path)
  x
}
save_dt <- function(x, name) fwrite(x, file.path(out, name), na = "")
keys <- c("site", "date")
sykeys <- c("site", "season_year")
datecols <- c(keys, "season_year", "local_month")
check_keys <- function(x, k) {
  if (anyNA(x[, ..k]) || anyDuplicated(x, by = k))
    stop("Missing or duplicate keys: ", paste(k, collapse = ", "))
}
daily <- file.path(md, "T05_daily_validation.csv")
cohort_path <- file.path(up, "T09_decline_cohort.csv")
vk_path <- file.path(up, "T10_validation_keys.csv")
ct <- read_dt(file.path(up, "T11_analysis_contract.csv"),
  c("input_md5", "cohort_md5", "validation_keys_md5", "n_sites",
    "n_days", "decline_sites", "decline_site_years"))
hash <- function(p) unname(tools::md5sum(p))
if (nrow(ct) != 1L || !identical(ct$input_md5, hash(daily)) ||
    !identical(ct$cohort_md5, hash(cohort_path)) ||
    !identical(ct$validation_keys_md5, hash(vk_path)))
  stop("05 results are missing or stale. Run 05 first.")
flux <- c("GPP_M0", "GPP_M1", "ET_M0", "ET_M1")
d <- read_dt(daily, c(datecols, flux))
d[, `:=`(date = as.character(date), local_month = as.integer(local_month))]
check_keys(d, keys)
vk <- read_dt(vk_path, datecols)
vk[, date := as.character(date)]
check_keys(vk, keys)
cohort <- read_dt(cohort_path, sykeys)[, ..sykeys]
check_keys(cohort, sykeys)
stopifnot(nrow(d) == ct$n_days, uniqueN(d$site) == ct$n_sites,
          nrow(vk) == nrow(d), nrow(merge(vk, d[, ..datecols], by = datecols)) == nrow(d),
          nrow(cohort) == ct$decline_site_years, uniqueN(cohort$site) == ct$decline_sites,
          nrow(merge(cohort, unique(d[, ..sykeys]), by = sykeys)) == nrow(cohort))


norm <- function(x) tolower(gsub("[^[:alnum:]]", "", x))
field <- function(x, key, aliases, required = TRUE) {
  override <- arg(key)
  choices <- if (nzchar(override)) override else aliases
  for (v in choices) {
    hit <- if (nzchar(override)) intersect(names(x), v) else names(x)[norm(names(x)) == norm(v)]
    if (length(hit) > 1L) stop("Ambiguous column: ", v)
    if (length(hit)) {
      if (!is.numeric(x[[hit]])) stop("Non-numeric column: ", hit)
      return(hit)
    }
  }
  if (required) stop("Missing ", key, ". Available columns: ", paste(names(x), collapse = ", "))
  NA_character_
}
proc_path <- arg("process-file", daily)
p <- if (identical(proc_path, daily)) d else read_dt(proc_path, keys)
p[, date := as.character(date)]
check_keys(p, keys)
map <- c(
  Gc0 = field(p, "gc0", c("Gc_M0", "M0_Gc", "Gc0", "Gcanopy_M0")),
  Gc1 = field(p, "gc1", c("Gc_M1", "M1_Gc", "Gc1", "Gcanopy_M1")),
  Ec0 = field(p, "ec0", c("Ec_M0", "M0_Ec", "Ec0", "transpiration_M0")),
  Ec1 = field(p, "ec1", c("Ec_M1", "M1_Ec", "Ec1", "transpiration_M1")),
  Ga0 = field(p, "ga0", c("Ga_M0", "M0_Ga", "Ga0", "Ga")))
process <- p[, ..keys]
for (k in names(map)) process[, (k) := p[[map[[k]]]]]
q <- merge(d[local_month %in% 9:11, c(datecols, flux), with = FALSE],
           cohort, by = sykeys)
q <- merge(q, process, by = keys, all.x = TRUE)
vpd_alias <- c("VPD_kPa", "VPD", "VPD_use", "VPD_M0", "VPD_Pa", "VPD_hPa")
vpd_path <- arg("vpd-file")
if (nzchar(vpd_path)) {
  f <- read_dt(vpd_path, keys)
  vf <- field(f, "vpd", vpd_alias)
} else {
  f <- d; vpd_path <- daily
  vf <- field(f, "vpd", vpd_alias, FALSE)
  if (is.na(vf)) {
    f <- p; vpd_path <- proc_path
    vf <- field(f, "vpd", vpd_alias, FALSE)
  }
  if (is.na(vf)) {
    vpd_path <- file.path(md, "forcing.csv")
    f <- read_dt(vpd_path, keys)
    vf <- field(f, "vpd", vpd_alias)
  }
}
f[, date := as.character(date)]
check_keys(f, keys)

auto_unit <- if (grepl("kpa$", norm(vf))) "kpa" else if (grepl("hpa$", norm(vf))) "hpa" else if (grepl("pa$", norm(vf))) "pa" else "native"
vunit <- tolower(arg("vpd-unit", auto_unit))
stopifnot(vunit %in% c("kpa", "pa", "hpa", "native"))
vfactor <- c(kpa = 1, pa = .001, hpa = .1, native = 1)[[vunit]]
vlabel <- if (vunit == "native") "VPD (input units)" else "VPD (kPa)"
v <- f[, ..keys]
v[, VPD := f[[vf]] * vfactor]
q <- merge(q, v, by = keys, all.x = TRUE)
if (vunit == "native") warning("VPD units unverified; use --vpd-unit=kPa, Pa or hPa after checking the forcing units.")


q[, active := Reduce(`&`, lapply(.SD, function(x) is.finite(x) & x >= 0)),
  .SDcols = c(flux, "Gc0", "Gc1", "Ec0", "Ec1", "Ga0", "VPD")]
q[, active := active & GPP_M0 >= .5 & ET_M0 >= .2 & Ec0 >= .1 &
    Gc0 > 0 & Ga0 > 0 & is.finite(Ga0/Gc0)]
audit <- q[, .(n_autumn_days = .N, n_active_days = sum(active)), by = site]
audit <- merge(unique(cohort[, .(site)]), audit, by = "site", all.x = TRUE)
audit[is.na(n_active_days), `:=`(n_autumn_days = 0L, n_active_days = 0L)]
audit[, included := n_active_days >= 20L]
a <- q[active & site %in% audit[included == TRUE, site]]
if (!nrow(a)) stop("No sites satisfy the autumn active-day criteria.")
setorder(a, site, date)
rel <- function(x0, x1) 100 * (sum(x1) / sum(x0) - 1)
st <- a[, .(n_site_years = uniqueN(season_year),
            dGPP = rel(GPP_M0, GPP_M1), dGc = rel(Gc0, Gc1),
            dEc = rel(Ec0, Ec1), dET = rel(ET_M0, ET_M1),
            GaGc = weighted.mean(Ga0/Gc0, Ec0),
            fT = sum(Ec0)/sum(ET_M0), VPD = mean(VPD)), by = site]
stopifnot(all(is.finite(unlist(st[, setdiff(names(st), "site"), with = FALSE], use.names = FALSE))))
st[, `:=`(gap_GPP_Gc = abs(dGPP)-abs(dGc),
          gap_Gc_Ec = abs(dGc)-abs(dEc),
          gap_Ec_ET = abs(dEc)-abs(dET),
          gap_GPP_ET = abs(dGPP)-abs(dET),
          P_C_T_signed = fifelse(abs(dGPP) >= ratio_min, dEc/dGPP, NA_real_),
          P_C_ET_signed = fifelse(abs(dGPP) >= ratio_min, dET/dGPP, NA_real_))]
st[, `:=`(P_C_T = abs(P_C_T_signed), P_C_ET = abs(P_C_ET_signed),
          chain_attenuation = gap_GPP_Gc >= 0 & gap_Gc_Ec >= 0 & gap_Ec_ET >= 0,
          reversal_T = dGPP*dEc < 0, reversal_ET = dGPP*dET < 0,
          water_chain = abs(dGPP) >= abs(dEc) & abs(dEc) >= abs(dET),
          dET_from_Ec = fT*dEc, nontransp_residual = dET - fT*dEc)]
if (any(st$fT > 1 + 1e-8)) warning("Ec/ET > 1 at some sites; retained for process inspection.")
setorder(st, site)
st[, ratio_eligible := is.finite(P_C_T) & is.finite(P_C_ET)]
r <- st[ratio_eligible == TRUE]
if (!nrow(r)) stop("No propagation ratios with |GPP change| >= ratio-min.")
nsite <- nrow(st); nratio <- nrow(r)

boot <- function(x, fun) {
  x <- as.matrix(x); n <- nrow(x)
  est <- if (n) fun(x) else NA_real_
  ci <- c(NA_real_, NA_real_)
  if (n >= 2L && is.finite(est)) {
    set.seed(719L)
    z <- vapply(seq_len(B), function(i)
      fun(x[sample.int(n, n, replace = TRUE), , drop = FALSE]), numeric(1))
    z <- z[is.finite(z)]
    if (length(z) >= .95*B) ci <- quantile(z, c(.025, .975), names = FALSE)
  }
  data.table(estimate = est, lo = ci[1], hi = ci[2], n_sites = n)
}
metrics <- c("dGPP", "dGc", "dEc", "dET", "gap_GPP_Gc", "gap_Gc_Ec",
             "gap_Ec_ET", "gap_GPP_ET", "P_C_T", "P_C_ET", "nontransp_residual")
sm <- rbindlist(lapply(metrics, function(k) {
  x <- st[[k]]
  z <- boot(x[is.finite(x)], function(y) median(y[, 1]))
  z[, `:=`(metric = k, unit = if (startsWith(k, "d")) "percent" else if (startsWith(k, "gap") || k == "nontransp_residual") "pp" else "1")]
  z
}))
rho <- function(x) {
  if (nrow(x) < 3L || length(unique(x[,1])) < 2L || length(unique(x[,2])) < 2L)
    return(NA_real_)
  cor(x[,1], x[,2], method = "spearman")
}
drivers <- c("GaGc", "fT", "VPD")
routes <- c("P_C_T", "P_C_ET")
assoc <- rbindlist(lapply(drivers, function(k) rbindlist(lapply(routes, function(m) {
  z <- boot(r[, c(k, m), with = FALSE], rho)
  z[, `:=`(driver = k, route = m)]
  z
}))))
assoc[, driver_unit := fifelse(driver == "VPD", if (vunit == "native") "unverified input units" else "kPa", "1")]
sm[, `:=`(active_sites = nsite, active_site_years = uniqueN(a, by = sykeys),
          active_days = nrow(a), ratio_min_pp = ratio_min,
          n_ratio_sites = nratio, n_full_chain = sum(st$chain_attenuation),
          n_water_chain = sum(st$water_chain))]
site_table <- merge(audit, st, by = "site", all.x = TRUE)
site_table[, `:=`(VPD_field = vf, VPD_source = vpd_path, VPD_input_unit = vunit,
                  Gc_M0_field = map[["Gc0"]], Gc_M1_field = map[["Gc1"]],
                  Ec_M0_field = map[["Ec0"]], Ec_M1_field = map[["Ec1"]],
                  Ga_M0_field = map[["Ga0"]], process_source = proc_path)]
save_dt(site_table, "T01_site_propagation.csv")
save_dt(sm, "T02_propagation_summary.csv")
save_dt(assoc, "T03_driver_relationships.csv")
save_dt(a[, ..datecols], "T04_active_day_keys.csv")


process_col <- c(GPP = "#B96345", Gc = "#829487", Ec = "#258B85", ET = "#354C80")
route_col <- c(P_C_T = "#258B85", P_C_ET = "#354C80")
bar <- copy(sm[metric %in% c("dGPP", "dGc", "dEc", "dET")])
bar[, variable := factor(sub("^d", "", metric), levels = c("ET", "Ec", "Gc", "GPP"))]
long <- rbindlist(lapply(routes, function(m) {
  r[, .(site, GaGc, fT, VPD, route = m, P = get(m),
        marker = paste(m, ifelse(get(paste0(m, "_signed")) < 0, "reverse", "same"), sep = "_"))]
}))
shapes <- c(P_C_T_same = 16, P_C_T_reverse = 1,
            P_C_ET_same = 17, P_C_ET_reverse = 2)
upper <- max(1.1, max(long$P)) * 1.20
ticks <- c(0, .25, .5, 1, 2^seq_len(max(1L, ceiling(log2(upper)))))
ticks <- ticks[ticks <= upper]

draw <- function(zh = FALSE, family = "sans") {
  tr <- function(en, cn) if (zh) cn else en
  th <- theme_classic(base_size = 9, base_family = family) +
    theme(plot.title = element_text(face = "bold", size = 10),
          plot.subtitle = element_text(size = 8, colour = "#46535A"),
          axis.text = element_text(colour = "#38454C", size = 8),
          axis.title = element_text(size = 9),
          panel.grid.major = element_line(colour = "#E5E7E9", linewidth = .25),
          legend.position = "none", plot.margin = margin(6, 8, 5, 6))
  p_a <- ggplot(bar, aes(estimate, variable, fill = variable)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = .4) +
    geom_col(width = .53, orientation = "y") +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = .15, linewidth = .5) +
    scale_fill_manual(values = process_col) +
    labs(title = tr("a  Signal attenuation", "a  碳水信号逐级衰减"),
         subtitle = tr("Site median and 95% CI", "站点中位数及95%置信区间"),
         x = tr("Relative change from M0 (%)", "相对于M0的变化（%）"), y = NULL) +
    th + theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())
  dep <- function(k, title, xlab, logx = FALSE) {
    z <- assoc[driver == k]
    sub <- sprintf(tr("Spearman rho: C to T %.2f | C to ET %.2f",
                      "Spearman相关：碳到蒸腾 %.2f｜碳到ET %.2f"),
                   z[route == "P_C_T", estimate], z[route == "P_C_ET", estimate])
    g <- ggplot(long, aes(x = .data[[k]], y = P, colour = route, shape = marker)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "#667078", linewidth = .4) +
      geom_point(size = 1.85, alpha = .78, stroke = .6) +
      scale_colour_manual(values = route_col) + scale_shape_manual(values = shapes) +
      scale_y_continuous(trans = "log1p", limits = c(0, upper), breaks = ticks,
                         labels = function(x) format(x, trim = TRUE, scientific = FALSE)) +
      labs(title = title, subtitle = sub, x = xlab,
           y = tr("Propagation ratio, P", "传播效率 P")) + th
    if (logx) g <- g + scale_x_log10()
    # Label amplified sites once, in panel b only; retain all points in every panel.
    if (k == "GaGc") {
      extreme <- long[P > 1]
      if (nrow(extreme) > 0L && nrow(extreme) <= 8L) {
        g <- g + geom_text(data = extreme, aes(label = site),
                          family = family, size = 2.5, hjust = 1.15, vjust = -.25,
                          check_overlap = TRUE, show.legend = FALSE)
      }
    }
    g
  }
  vlab <- "VPD"
  plots <- list(p_a,
    dep("GaGc", tr("b  Aerodynamic coupling", "b  空气动力与冠层导度"),
        tr("Ga/Gc (log scale)", "Ga/Gc（对数坐标）"), TRUE),
    dep("fT", tr("c  Transpiration fraction", "c  蒸腾占比"),
        tr("Ec/ET", "Ec/ET")),
    dep("VPD", tr("d  Atmospheric water demand", "d  大气水分需求"), vlab))
  name <- paste0("Figure4_carbon_water_signal_propagation", if (zh) "_CN" else "", ".png")
  device <- list(filename = file.path(out, name), width = 180, height = 162,
                 units = "mm", res = 600, bg = "white")
  if (capabilities("cairo")) device$type <- "cairo"
  do.call(grDevices::png, device)
  on.exit(grDevices::dev.off())
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(1, 1, .17), "null"))))
  for (i in seq_along(plots))
    print(plots[[i]], vp = viewport(layout.pos.row = (i-1L)%/%2L+1L,
                                  layout.pos.col = (i-1L)%%2L+1L))
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:2))
  gp <- gpar(fontfamily = family, fontsize = 8)
  grid.points(x = .055, y = .72, pch = 16, size = unit(1.8, "mm"), gp = gpar(col = route_col[[1]]))
  grid.text(tr("Carbon to transpiration", "碳吸收到冠层蒸腾"), x = .075, y = .72, just = "left", gp = gp)
  grid.points(x = .43, y = .72, pch = 17, size = unit(1.8, "mm"), gp = gpar(col = route_col[[2]]))
  grid.text(tr("Carbon to ET", "碳吸收到总ET"), x = .45, y = .72, just = "left", gp = gp)
  grid.points(x = .71, y = .72, pch = 1, size = unit(1.8, "mm"), gp = gpar(col = "#46535A"))
  grid.text(tr("Hollow: reversal", "空心：反向响应"), x = .73, y = .72, just = "left", gp = gp)
  grid.text(tr("b-d: log(1 + P) axis; ticks show P. Dashed line: P = 1.",
               "b–d：log(1+P)纵坐标，刻度显示P原值；虚线为P=1。"),
            y = .23, gp = gpar(fontfamily = family, fontsize = 7.5, col = "#46535A"))
  popViewport(2)
}
draw()

cn_font <- Sys.getenv("PML_CN_FONT", "")
if (!nzchar(cn_font) && nzchar(Sys.which("fc-list"))) {
  fonts <- tryCatch(system2("fc-list", c(":lang=zh", "family"),
                            stdout = TRUE, stderr = FALSE), error = function(e) character())
  for (f in c("Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei",
              "WenQuanYi Micro Hei", "Noto Sans CJK")) {
    if (any(grepl(f, fonts, fixed = TRUE))) { cn_font <- f; break }
  }
}
if (nzchar(cn_font) && capabilities("cairo")) {
  draw(TRUE, cn_font)
} else {
  warning("Chinese figure skipped: install a CJK font and Cairo, or set PML_CN_FONT.")
}


old <- c("Figure4_carbon_water_signal_propagation.pdf",
         "Figure4_carbon_water_signal_propagation_CN.pdf",
         as.vector(outer(c("FigureS2_process_diagnostics", "FigureS2_process_diagnostics_CN"),
                         c(".png", ".pdf"), paste0)))
old <- file.path(out, old)
old <- old[file.exists(old) & !dir.exists(old)]
if (length(old) && !all(file.remove(old))) warning("Some obsolete figures could not be removed.")
cat(sprintf("Active sample: %d sites, %d site-years, %d days; ratio sample: %d sites\n",
            nsite, uniqueN(a, by = sykeys), nrow(a), nratio))
cat(sprintf("Full magnitude chain: %d/%d sites; reverse T: %d; reverse ET: %d\n",
            sum(st$chain_attenuation), nsite, sum(st$reversal_T), sum(st$reversal_ET)))
print(sm[, .(metric, estimate, lo, hi, n_sites)])
print(assoc[, .(driver, route, estimate, lo, hi, n_sites)])
cat("Done. Figure 4 (English):", file.path(out, "Figure4_carbon_water_signal_propagation.png"), "\n")
if (nzchar(cn_font) && capabilities("cairo"))
  cat("Figure 4 (Chinese):", file.path(out, "Figure4_carbon_water_signal_propagation_CN.png"), "\n")
