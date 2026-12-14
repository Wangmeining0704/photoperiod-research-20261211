check_photoperiod <- function(d) {
  s <- d[is.finite(dayl) & dayl > 0,
         .(dayl_max = max(dayl)), by = site]
  z <- merge(d[is.finite(dayl) & is.finite(PC),
               .(site, dayl, PC)], s, by = "site", all = FALSE)
  result <- z[, .(n_days = .N,
                  max_abs_error = max(abs(PC - dayl / dayl_max)),
                  match_within_1e_8 = max(abs(PC - dayl / dayl_max)) <= 1e-8),
              by = site]
  write_table(result, "Results/01_data_audit/T04_photoperiod_check.csv")
  cat("PC equals dayl/site-wide maximum at",
      sum(result$match_within_1e_8), "of", nrow(result), "sites (tolerance 1e-8).\n")
}
