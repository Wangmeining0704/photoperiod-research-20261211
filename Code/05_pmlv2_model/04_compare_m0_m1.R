suppressPackageStartupMessages({library(data.table); library(ggplot2); library(grid)})
setDTthreads(1L)
args <- commandArgs(TRUE)
arg <- function(k, default) {
  x <- args[startsWith(args, paste0("--", k, "="))]
  stopifnot(length(x) <= 1L)
  if (length(x)) substring(x, nchar(k) + 4L) else default
}
gmin <- as.numeric(arg("gpp-min", "0"))
emin <- as.numeric(arg("et-min", "0"))
cohort_path <- arg("asym-cohort", "")
stopifnot(is.finite(gmin), gmin >= 0, is.finite(emin), emin >= 0)
B <- 4000L
model_dir <- "Results/05_pmlv2_model"
out <- model_dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(out, "T11_analysis_contract.csv"))
read_checked <- function(path, cols) {
  x <- fread(path)
  if (!all(cols %in% names(x))) stop("Missing columns in ", path)
  x
}
save_table <- function(d, name) fwrite(d, file.path(out, name), na = "")
keys <- c("site", "season_year")
daily_path <- file.path(model_dir, "T05_daily_validation.csv")
d <- read_checked(daily_path, c(keys, "date", "local_month",
                  "GPP_obs", "GPP_M0", "GPP_M1", "ET_obs", "ET_M0", "ET_M1"))
if (anyNA(d[, c(keys, "date", "local_month"), with = FALSE]))
  stop("Missing site/date/season identifiers.")
d[, date := as.character(date)]
d[, local_month := as.integer(local_month)]
if (anyDuplicated(d, by = c("site", "date"))) stop("Duplicated site-date in validation table.")
if (!all(d$local_month %in% 1:12)) stop("Invalid local_month.")
split_path <- file.path(model_dir, "T02_calibration_validation_dates.csv")
sp <- read_checked(split_path, c("site", "date", "split"))[split == 2L, .(site, date)]
sp[, date := as.character(date)]
if (anyDuplicated(sp, by = c("site", "date")) ||
    nrow(sp) != nrow(d) ||
    nrow(merge(sp, d[, .(site, date)], by = c("site", "date"))) != nrow(d))
  stop("T05 does not match the independent validation dates in T02.")
status <- read_checked(file.path(model_dir, "T04_model_run_status.csv"), c("site", "status"))
if (anyDuplicated(status$site) || !all(status$status == "completed") ||
    !setequal(status$site, d$site)) stop("Model completion status and validation sites disagree.")
models <- c("M0", "M1")
if (all(c("GPP_M2", "ET_M2") %in% names(d))) models <- c(models, "M2")
if (xor("GPP_M2" %in% names(d), "ET_M2" %in% names(d))) stop("Incomplete M2 output.")
scenarios <- c("obs", models)
vars <- as.vector(outer(c("GPP", "ET"), scenarios, paste, sep = "_"))
if (!all(vapply(d[, ..vars], function(x) is.numeric(x) && all(is.finite(x) & x >= 0), logical(1))))
  stop("Nonfinite or negative flux values. Check the existing evaluation mask; no silent deletion.")
setorder(d, site, date)
n_sites <- uniqueN(d$site)
n_years <- uniqueN(d, by = keys)
n_days <- nrow(d)
cat(sprintf("Validated input: %d sites, %d site-years, %d paired days\n", n_sites, n_years, n_days))


boot <- function(x, seed = 719L) {
  x <- as.matrix(x)
  if (!nrow(x) || !all(is.finite(x))) stop("Invalid bootstrap input.")
  est <- apply(x, 2, median)
  if (nrow(x) < 2L) {
    return(data.table(metric = colnames(x), estimate = as.numeric(est),
                      lo = NA_real_, hi = NA_real_, n_sites = nrow(x)))
  }
  set.seed(seed)
  bt <- vapply(seq_len(B), function(i) {
    apply(x[sample.int(nrow(x), nrow(x), replace = TRUE), , drop = FALSE], 2, median)
  }, numeric(ncol(x)))
  bt <- matrix(bt, nrow = ncol(x))
  ci <- t(apply(bt, 1, quantile, probs = c(.025, .975), names = FALSE))
  data.table(metric = colnames(x), estimate = as.numeric(est),
             lo = ci[, 1], hi = ci[, 2], n_sites = nrow(x))
}


skill <- rbindlist(lapply(c("All", "Autumn"), function(period) {
  q <- if (period == "All") d else d[local_month %in% 9:11]
  rbindlist(lapply(c("GPP", "ET"), function(v) {
    o <- paste0(v, "_obs")
    rbindlist(lapply(models, function(m) {
      s <- paste0(v, "_", m)
      ans <- q[, {
        obs <- get(o); sim <- get(s); err <- sim - obs
        .(n_days = .N, n_years = uniqueN(season_year),
          bias = mean(err), RMSE = sqrt(mean(err^2)))
      }, by = site]
      ans[, `:=`(period = period, variable = v, model = m)]
      ans
    }))
  }))
}))
save_table(skill, "T01_site_skill.csv")

skill_sum <- rbindlist(lapply(c("All", "Autumn"), function(p) {
  rbindlist(lapply(c("GPP", "ET"), function(v) {
    rbindlist(lapply(c("bias", "RMSE"), function(k) {
      q <- dcast(skill[period == p & variable == v], site ~ model, value.var = k)
      q <- q[Reduce(`&`, lapply(q[, ..models], is.finite))]
      if (!nrow(q)) stop("No common sites for ", p, "/", v, "/", k)
      x <- q[, ..models]
      for (m in setdiff(models, "M0")) x[, (paste0(m, "_minus_M0")) := get(m) - M0]
      a <- boot(x)
      a[, `:=`(period = p, variable = v, statistic = k)]
      a
    }))
  }))
}))
save_table(skill_sum, "T02_skill_paired_summary.csv")


mon <- d[, {
  x <- list(n_days = .N)
  for (m in models) x[[m]] <- mean(get(paste0("GPP_", m)) - GPP_obs)
  x
}, by = .(site, season_year, local_month)][n_days >= 18L]
if (!nrow(mon)) stop("No eligible site-year-months.")
mon_site <- mon[, lapply(.SD, median), by = .(site, local_month), .SDcols = models]
mon_sum <- rbindlist(lapply(sort(unique(mon_site$local_month)), function(k) {
  x <- boot(mon_site[local_month == k, ..models], seed = 1000L + k)
  x[, `:=`(local_month = k, model = metric)]
  x
}))
save_table(mon, "T03_monthly_gpp_site_year_bias.csv")
save_table(mon_sum, "T04_monthly_gpp_bias_summary.csv")


a <- d[local_month %in% c(9L, 11L),
       c(list(n = .N), lapply(.SD, mean)), by = .(site, season_year, local_month),
       .SDcols = vars][n >= 18L]
sep <- a[local_month == 9L]; nov <- a[local_month == 11L]
sep[, local_month := NULL]; nov[, local_month := NULL]
sy <- merge(sep, nov, by = keys, suffixes = c("_9", "_11"))
eligible <- rep(TRUE, nrow(sy))
for (m in scenarios) {
  eligible <- eligible & sy[[paste0("GPP_", m, "_9")]] > gmin &
                         sy[[paste0("ET_", m, "_9")]] > emin
}
sy <- sy[eligible]
if (nzchar(cohort_path)) {
  original <- read_checked(cohort_path, keys)[, ..keys]
  if (anyDuplicated(original, by = keys) || anyNA(original))
    stop("Original cohort must contain unique, nonmissing site-season_year keys.")
  matched <- merge(original, sy, by = keys)
  if (nrow(matched) != nrow(original))
    stop("Some original cohort keys fail the declared eligibility rules; inspect original thresholds.")
  sy <- matched
}
if (!nrow(sy)) stop("No eligible decline site-years.")
for (m in scenarios) {
  g <- 100 * (1 - sy[[paste0("GPP_", m, "_11")]] / sy[[paste0("GPP_", m, "_9")]])
  e <- 100 * (1 - sy[[paste0("ET_", m, "_11")]] / sy[[paste0("ET_", m, "_9")]])
  sy[, (paste0("D_GPP_", m)) := g]
  sy[, (paste0("D_ET_", m)) := e]
  sy[, (paste0("ID_", m)) := g - e]
}
ids <- paste0("ID_", scenarios)
if (!all(vapply(sy[, ..ids], function(x) all(is.finite(x)), logical(1))))
  stop("Nonfinite decline contrast; check denominator thresholds.")
asite <- sy[, lapply(.SD, median), by = site, .SDcols = ids]
for (m in models) asite[, (paste0("AE_", m)) := abs(get(paste0("ID_", m)) - ID_obs)]
for (m in setdiff(models, "M0"))
  asite[, (paste0("dAE_", m)) := get(paste0("AE_", m)) - AE_M0]
asum <- boot(asite[, setdiff(names(asite), "site"), with = FALSE])
n_asite <- nrow(asite); n_ayear <- nrow(sy)
save_table(sy, "T05_asymmetry_site_year.csv")
save_table(sy[, ..keys], "T09_decline_cohort.csv")
save_table(d[, .(site, date, season_year, local_month)], "T10_validation_keys.csv")

save_table(asite, "T06_asymmetry_site.csv")
save_table(asum, "T07_asymmetry_paired_summary.csv")


cols <- c(M0 = "#187C90", M1 = "#C65E39")
theme_set(theme_classic(base_size = 9) +
  theme(plot.title = element_text(face = "bold", size = 10),
        plot.subtitle = element_text(size = 8, colour = "#46535A"),
        panel.grid.major = element_line(colour = "#E5E7E9", linewidth = .25),
        legend.position = "top", legend.title = element_blank(),
        plot.margin = margin(6, 8, 6, 6)))

scatter <- function(v, m, tag) {
  vv <- paste0(v, "_", c("obs", "M0", "M1"))
  top <- max(unlist(d[, ..vv], use.names = FALSE))
  lim <- max(1, top, pretty(c(0, top), n = 4))
  unit <- if (v == "GPP") "g C m⁻² d⁻¹" else "mm d⁻¹"
  rmse <- skill_sum[period == "All" & variable == v &
                      statistic == "RMSE" & metric == m, estimate][1]
  ggplot(d, aes(x = .data[[paste0(v, "_obs")]],
                y = .data[[paste0(v, "_", m)]])) +
    geom_point(colour = cols[[m]], size = .24, alpha = .19, stroke = 0) +
    geom_abline(slope = 1, intercept = 0, linetype = "longdash", linewidth = .4) +
    coord_fixed(xlim = c(0, lim), ylim = c(0, lim), expand = FALSE) +
    labs(title = paste(tag, m, v, sep = "   "),
         subtitle = sprintf("Median site RMSE = %.2f", rmse),
         x = paste0("Observed ", v, " (", unit, ")"),
         y = paste0("Simulated ", v, " (", unit, ")")) +
    theme(panel.border = element_rect(colour = "#4D565B", fill = NA, linewidth = .35),
          axis.line = element_blank())
}

p_e <- ggplot(mon_sum[model %in% c("M0", "M1")],
              aes(local_month, estimate, colour = model, fill = model)) +
  annotate("rect", xmin = 8.5, xmax = 11.5, ymin = -Inf, ymax = Inf,
           fill = "#C4B69F", alpha = .14) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = .4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .15, colour = NA) +
  geom_line(linewidth = .8) + geom_point(size = 1.7) +
  scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  scale_x_continuous(breaks = 1:12) +
  labs(title = "e  Seasonal GPP bias",
       subtitle = "Site median and bootstrap CI",
       x = "Local seasonal month", y = "Simulated − observed (g C m⁻² d⁻¹)")


q <- melt(asite[, .(site, ID_obs, ID_M0, ID_M1)],
          id.vars = c("site", "ID_obs"), variable.name = "model",
          value.name = "sim")
q[, model := sub("^ID_", "", model)]
rng <- range(c(0, q$ID_obs, q$sim))
lim <- range(c(rng, pretty(rng, n = 4)))
if (diff(lim) == 0) lim <- c(-1, 1)
p_f <- ggplot(q, aes(ID_obs, sim, colour = model)) +
  geom_hline(yintercept = 0, colour = "#B5BFC4", linewidth = .3) +
  geom_vline(xintercept = 0, colour = "#B5BFC4", linewidth = .3) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = .4) +
  geom_point(size = 1.7, alpha = .7) +
  scale_colour_manual(values = cols) + coord_fixed(xlim = lim, ylim = lim) +
  labs(title = "f  Carbon–water asymmetry",
       subtitle = sprintf("%d sites | %d site-years", n_asite, n_ayear),
       x = "Observed decline contrast (pp)", y = "Simulated decline contrast (pp)")


save_figure <- function(p, name, height) {
  device <- list(filename = file.path(out, name), width = 180,
                 height = height, units = "mm", res = 600, bg = "white")
  if (capabilities("cairo")) device$type <- "cairo"
  do.call(grDevices::png, device)
  on.exit(grDevices::dev.off())
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(length(p) / 2, 2)))
  for (i in seq_along(p))
    print(p[[i]], vp = viewport(layout.pos.row = (i-1L)%/%2L+1L,
                               layout.pos.col = (i-1L)%%2L+1L))
  popViewport()
}
save_figure(list(scatter("GPP", "M0", "a"), scatter("GPP", "M1", "b"),
                 scatter("ET", "M0", "c"), scatter("ET", "M1", "d")),
            "Figure3_skill_4panels.png", 184)
save_figure(list(p_e, p_f), "Figure3_bias_asymmetry_2panels.png", 105)

save_table(data.table(input_md5 = unname(tools::md5sum(daily_path)),
                      cohort_md5 = unname(tools::md5sum(file.path(out,"T09_decline_cohort.csv"))),
                      validation_keys_md5 = unname(tools::md5sum(file.path(out,"T10_validation_keys.csv"))),
                      n_sites = n_sites, n_site_years = n_years, n_days = n_days,
                      decline_sites = n_asite, decline_site_years = n_ayear,
                      gpp_min = gmin, et_min = emin,
                      scenarios = paste(scenarios, collapse = ",")),
           "T11_analysis_contract.csv")


old <- c("Figure3_model_evaluation", "Figure3_skill_full_range",
         "FigureS1_site_mean_evaluation", "Figure3_skill_4panels",
         "Figure3_bias_asymmetry_2panels")
old <- c(old, paste0(old, "_CN"))
paths <- as.vector(outer(old, c(".png", ".pdf"), paste0))
keep <- c("Figure3_skill_4panels.png", "Figure3_bias_asymmetry_2panels.png")
paths <- file.path(out, setdiff(paths, keep))
paths <- paths[file.exists(paths) & !dir.exists(paths)]
if (length(paths) && !all(file.remove(paths))) warning("Could not remove some old figures.")
print(skill_sum[metric == "M1_minus_M0"])
print(asum)
cat("Done. Figure 3: two PNG files in", out, "\n")
