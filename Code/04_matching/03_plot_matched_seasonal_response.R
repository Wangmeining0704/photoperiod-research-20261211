suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})
out <- "Results/04_matching"
s <- fread(file.path(out, "T05_matched_site_level.csv"))
stat <- fread(file.path(out, "T06_matched_summary.csv"))
meta <- fread("Results/02_site_selection/T02_eligible_site_years.csv")
meta <- unique(meta[site %in% s$site, .(site, lat, IGBP)])
stopifnot(nrow(s) >= 3L, !anyDuplicated(s$site),
          nrow(stat) == 1L, stat$n_sites == nrow(s),
          stat$n_pairs == sum(s$n_pairs), stat$n_site_years == sum(s$n_years),
          !anyDuplicated(meta$site),
          isTRUE(all.equal(stat$median_contrast, median(s$contrast))))
s <- merge(s, meta, by = "site", all.x = TRUE)
stopifnot(all(is.finite(s$lat)), all(is.finite(s$R_GPP)),
          all(is.finite(s$R_ET)), all(is.finite(s$contrast)),
          all(is.finite(c(stat$median_contrast, stat$CI95_lo, stat$CI95_hi))))
fwrite(s, file.path(out, "T08_matched_response_site_attributes.csv"), na = "")

blue <- "#187C90"
orange <- "#C65E39"
theme_set(theme_classic(base_size = 9, base_family = "sans") +
  theme(plot.title = element_text(size = 10, face = "bold"),
        plot.subtitle = element_text(size = 8, colour = "#46535A"),
        axis.text = element_text(size = 8, colour = "#38454C"),
        axis.title = element_text(size = 9),
        panel.grid.major = element_line(colour = "#E5E7E9", linewidth = .25),
        plot.margin = margin(6, 8, 6, 8)))

flux <- melt(s[, .(site, GPP = 100*R_GPP, ET = 100*R_ET)],
             id.vars = "site", variable.name = "flux", value.name = "response")
flux[, flux := factor(flux, levels = c("ET", "GPP"))]
flux_col <- c(GPP = orange, ET = blue)
p_a <- ggplot(flux, aes(response, flux, colour = flux, fill = flux)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "#667078", linewidth = .4) +
  geom_boxplot(orientation = "y", width = .42, outlier.shape = NA,
               alpha = .16, linewidth = .5) +
  geom_point(position = position_jitter(width = 0, height = .10, seed = 24),
             size = 2, alpha = .8) +
  scale_colour_manual(values = flux_col, guide = "none") +
  scale_fill_manual(values = flux_col, guide = "none") +
  labs(title = "a  Matched autumn responses",
       subtitle = sprintf("Site medians: GPP %.2f%% | ET %.2f%%",
                          median(s$R_GPP)*100, median(s$R_ET)*100),
       x = "Autumn relative to spring (%)", y = NULL) +
  theme(panel.grid.major.y = element_blank())

mid <- 100*stat$median_contrast
lo <- 100*stat$CI95_lo
hi <- 100*stat$CI95_hi
clim <- range(c(0, 100*s$contrast, lo, hi))
clim <- clim + c(-1, 1)*max(4, .05*diff(clim))
p_b <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "#667078", linewidth = .4) +
  geom_point(data = s, aes(100*contrast, 2),
             position = position_jitter(width = 0, height = .12, seed = 25),
             colour = blue, size = 2.1, alpha = .82) +
  annotate("segment", x = lo, xend = hi, y = 1, yend = 1,
           colour = orange, linewidth = .85) +
  annotate("segment", x = lo, xend = lo, y = .95, yend = 1.05,
           colour = orange, linewidth = .65) +
  annotate("segment", x = hi, xend = hi, y = .95, yend = 1.05,
           colour = orange, linewidth = .65) +
  annotate("point", x = mid, y = 1, shape = 18, size = 3.3, colour = orange) +
  scale_y_continuous(breaks = c(1, 2), labels = c("Median (95% CI)", "Sites"),
                     limits = c(.55, 2.45), expand = expansion(mult = 0)) +
  coord_cartesian(xlim = clim) +
  labs(title = "b  Paired carbon-water contrast",
       subtitle = sprintf("%.2f pp [%.2f, %.2f]", mid, lo, hi),
       x = "GPP - ET response (pp)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank())

rho <- if (uniqueN(abs(s$lat)) > 1L && uniqueN(s$contrast) > 1L)
  cor(abs(s$lat), s$contrast, method = "spearman") else NA_real_
p_c <- ggplot(s, aes(abs(lat), 100*contrast)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             colour = "#667078", linewidth = .4) +
  geom_point(colour = blue, size = 2.2, alpha = .82) +
  scale_x_continuous(expand = expansion(mult = .07)) +
  coord_cartesian(ylim = clim) +
  labs(title = "c  Latitude dependence",
       subtitle = sprintf("Spearman rho = %.2f", rho),
       x = "Absolute latitude (degrees)", y = "GPP - ET response (pp)")

s[, PFT := trimws(as.character(IGBP))]
s[is.na(PFT) | PFT == "", PFT := "Unknown"]
lev <- rev(sort(unique(s$PFT)))
s[, pos := match(PFT, lev)]
g <- s[, .(mid = median(contrast)*100, n = .N), by = .(PFT, pos)]
setorder(g, pos)
p_d <- ggplot(s, aes(100*contrast, pos)) +
  geom_vline(xintercept = 0, linetype = "dashed",
             colour = "#667078", linewidth = .4) +
  geom_point(position = position_jitter(width = 0, height = .09, seed = 26),
             colour = blue, size = 2, alpha = .82) +
  geom_point(data = g[n >= 2L], aes(mid, pos), inherit.aes = FALSE,
             colour = orange, shape = 18, size = 3) +
  scale_y_continuous(breaks = g$pos, labels = sprintf("%s (n=%d)", g$PFT, g$n),
                     expand = expansion(add = .5)) +
  coord_cartesian(xlim = clim) +
  labs(title = "d  Variation across vegetation types",
       subtitle = "Diamonds: group medians (n >= 2)",
       x = "GPP - ET response (pp)", y = NULL) +
  theme(panel.grid.major.y = element_blank())

draw <- function() {
  device <- list(filename = file.path(out, "Figure2_matched_seasonal_responses.png"),
                 width = 180, height = 148, units = "mm", res = 600, bg = "white")
  if (capabilities("cairo")) device$type <- "cairo"
  do.call(grDevices::png, device)
  on.exit(grDevices::dev.off())
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(2, 2)))
  plots <- list(p_a, p_b, p_c, p_d)
  for (i in seq_along(plots))
    print(plots[[i]], vp = viewport(layout.pos.row = (i-1L)%/%2L+1L,
                                    layout.pos.col = (i-1L)%%2L+1L))
  popViewport()
}
draw()
cat("Figure 2:", nrow(s), "sites;", stat$n_site_years,
    "site-years;", stat$n_pairs, "pairs.\n")
