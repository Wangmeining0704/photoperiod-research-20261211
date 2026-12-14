match_one_site_year <- function(x) {
  vars <- c("Tavg_use", "Rs_use", "VPD_use", "LAI_use")
  site_id <- x$site[1]
  yr <- x$season_year[1]
  summary_row <- function(status, n_pre_s = 0L, n_pre_a = 0L,
                          n_pairs = 0L, pre = rep(NA_real_, 4), post = rep(NA_real_, 4)) {
    as.data.table(c(list(site = site_id, season_year = yr, status = status,
                         n_spring_available = n_pre_s, n_autumn_available = n_pre_a,
                         n_pairs = n_pairs),
                    setNames(as.list(pre), paste0("pre_", vars)),
                    setNames(as.list(post), paste0("post_", vars))))
  }
  valid <- x[local_month %in% c(3:5, 9:11)]
  valid <- valid[complete.cases(valid[, ..vars])]
  s <- valid[local_month %in% 3:5]
  a <- valid[local_month %in% 9:11]
  ns <- nrow(s); na <- nrow(a)
  if (min(ns, na) < max(12L, cfg$min_matched_pairs))
    return(list(q = summary_row("insufficient_covariate_days", ns, na), p = data.table()))

  pooled_scale <- sapply(vars, function(v) sd(c(s[[v]], a[[v]])))
  pooled_scale[!is.finite(pooled_scale) | pooled_scale < 1e-8] <- 1
  standard_diff <- function(spring, autumn) {
    vapply(vars, function(v) (msafe(autumn[[v]]) - msafe(spring[[v]])) / pooled_scale[v], numeric(1))
  }
  pre <- standard_diff(s, a)

  for (v in vars) {
    lo <- max(min(s[[v]]), min(a[[v]]))
    hi <- min(max(s[[v]]), max(a[[v]]))
    if (lo >= hi) return(list(q = summary_row("no_common_support", ns, na, pre = pre),
                             p = data.table()))
    s <- s[get(v) >= lo & get(v) <= hi]
    a <- a[get(v) >= lo & get(v) <= hi]
    if (min(nrow(s), nrow(a)) < cfg$min_matched_pairs)
      return(list(q = summary_row("few_days_in_common_support", ns, na, pre = pre),
                  p = data.table()))
  }

  cost <- matrix(0, nrow(a), nrow(s))
  ok <- matrix(TRUE, nrow(a), nrow(s))
  for (v in vars) {
    distance <- abs(outer(a[[v]], s[[v]], "-")) / pooled_scale[v]
    ok <- ok & distance <= cfg$match_caliper_sd
    cost <- cost + distance^2
  }
  candidates <- which(ok, arr.ind = TRUE)
  if (!nrow(candidates))
    return(list(q = summary_row("no_pairs_under_calipers", ns, na, pre = pre),
                p = data.table()))
  candidates <- candidates[order(cost[cbind(candidates[, 1], candidates[, 2])],
                                 candidates[, 1], candidates[, 2]), , drop = FALSE]
  used_a <- rep(FALSE, nrow(a)); used_s <- rep(FALSE, nrow(s))
  ai <- integer(0); si <- integer(0)
  for (i in seq_len(nrow(candidates))) {
    ja <- candidates[i, 1]; js <- candidates[i, 2]
    if (!used_a[ja] && !used_s[js]) {
      ai <- c(ai, ja); si <- c(si, js)
      used_a[ja] <- TRUE; used_s[js] <- TRUE
      if (length(ai) == min(nrow(s), nrow(a))) break
    }
  }
  if (length(ai) < cfg$min_matched_pairs)
    return(list(q = summary_row("too_few_pairs", ns, na, length(ai), pre),
                p = data.table()))

  gpp_floor <- cfg$min_peak_fraction * qsafe(x$GPP_use)
  et_floor <- cfg$min_peak_fraction * qsafe(x$ET_use)
  if (!is.finite(gpp_floor) || !is.finite(et_floor))
    return(list(q = summary_row("unstable_flux_baselines", ns, na, length(ai), pre),
                p = data.table()))
  accepted_outcomes <- is.finite(s$GPP_use[si]) & is.finite(a$GPP_use[ai]) &
    is.finite(s$ET_use[si]) & is.finite(a$ET_use[ai]) &
    s$GPP_use[si] > gpp_floor & s$ET_use[si] > et_floor &
    s$GPP_use[si] > 0 & s$ET_use[si] > 0
  accepted_outcomes[is.na(accepted_outcomes)] <- FALSE
  ai <- ai[accepted_outcomes]
  si <- si[accepted_outcomes]
  if (length(ai) < cfg$min_matched_pairs)
    return(list(q = summary_row("too_few_stable_flux_pairs", ns, na, length(ai), pre),
                p = data.table()))
  post <- standard_diff(s[si], a[ai])
  if (any(!is.finite(post)) || any(abs(post) > cfg$match_max_smd))
    return(list(q = summary_row("poor_post_match_balance", ns, na, length(ai), pre, post),
                p = data.table()))

  pairs <- data.table(site = site_id, season_year = yr,
                      spring_date = s$date[si], autumn_date = a$date[ai],
                      spring_GPP = s$GPP_use[si], autumn_GPP = a$GPP_use[ai],
                      spring_ET = s$ET_use[si], autumn_ET = a$ET_use[ai])

  list(q = summary_row("accepted", ns, na, length(ai), pre, post), p = pairs)
}

match_spring_autumn <- function(d) {
  z <- d[local_month %in% c(3:5, 9:11)]
  pieces <- split(z, by = c("site", "season_year"), keep.by = TRUE, sorted = TRUE)
  results <- lapply(pieces, match_one_site_year)
  q <- rbindlist(lapply(results, `[[`, "q"), fill = TRUE)
  pairs <- rbindlist(lapply(results, `[[`, "p"), fill = TRUE)
  write_table(q, "Results/04_matching/T01_match_quality.csv")
  write_table(q[, .(n_site_years = .N), by = status],
              "Results/04_matching/T02_match_exclusion_reasons.csv")
  write_table(pairs, "Results/04_matching/T03_accepted_pairs.csv")
  cat("Matching:", sum(q$status == "accepted"), "accepted site-years across",
      uniqueN(q[q$status == "accepted"]$site), "sites;", nrow(pairs), "pairs.\n")
  list(quality = q, pairs = pairs)
}
