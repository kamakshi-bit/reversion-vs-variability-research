# Observed vs expected transitions. General: works on transition_matrices output.
# The null is fluctuation around a stable personal level plus population drift;
# excess over it would indicate sustained individual change.

KEYS <- c("arm", "test", "interval", "from", "to")

#' Summarise simulated transition percentages per cell.
#' @param sims transition_matrices output with a sim column (one null).
#' @return KEYS..., exp_pct (mean), exp_lo, exp_hi (2.5/97.5 percentiles), exp_row_n.
summarise_expected <- function(sims) {
  sims[, .(exp_pct = mean(pct, na.rm = TRUE), exp_lo = stats::quantile(pct, .025, na.rm = TRUE),
           exp_hi = stats::quantile(pct, .975, na.rm = TRUE), exp_row_n = mean(row_n)), by = KEYS]
}

#' Excess = observed - expected (simulation mean) per cell.
#' @param obs transition_matrices output (observed). @param expd summarise_expected output.
excess_table <- function(obs, expd) {
  m <- merge(expd, obs[, c(KEYS, "n", "row_n", "pct"), with = FALSE], by = KEYS)
  data.table::setnames(m, c("n", "row_n", "pct"), c("obs_n", "obs_row_n", "obs_pct"))
  m[, excess := obs_pct - exp_pct][]
}

#' Classify an interval against zero.
#' @param lo,hi Interval bounds.
classify_excess <- function(lo, hi) data.table::fcase(lo > 0, "above", hi < 0, "below", default = "consistent")

#' Excess and arm comparison with combined intervals.
#' Each cluster-bootstrap replicate of the observed table is paired with one
#' randomly drawn simulated trial; percentiles of observed_b - expected_s give
#' the excess interval (bootstrap + simulation uncertainty), used for every
#' above / consistent / below classification. The arm difference
#' D = excess(arm2) - excess(arm1) uses the same pairs; p is a normal
#' approximation with the paired-draw SE.
#' @param obs Observed transition table. @param boot Bootstrapped tables (boot column).
#' @param sims Simulated tables for one null (sim column). @param arms c(arm1, arm2).
#' @return list(ex = per-cell table, arm = arm comparison per cell, pairs = paired draws d).
analyse_excess <- function(obs, boot, sims, arms) {
  ex <- excess_table(obs, summarise_expected(sims))
  sim_ids <- unique(sims$sim)
  map <- data.table::data.table(boot = unique(boot$boot))[, sim := sim_ids[sample.int(length(sim_ids), .N, replace = TRUE)]]
  pr <- merge(merge(boot[, c("boot", KEYS, "pct"), with = FALSE], map, by = "boot"),
              sims[, c("sim", KEYS, "pct"), with = FALSE], by = c("sim", KEYS), suffixes = c("_b", "_s"))
  pr[, d := pct_b - pct_s]
  ci <- pr[, .(excess_lo = stats::quantile(d, .025, na.rm = TRUE), excess_hi = stats::quantile(d, .975, na.rm = TRUE)), by = KEYS]
  ex <- merge(ex, ci, by = KEYS)
  ex[, vs_noise := classify_excess(excess_lo, excess_hi)]
  k <- setdiff(KEYS, "arm")
  w <- data.table::dcast(pr[arm %in% arms], boot + test + interval + from + to ~ arm, value.var = "d")
  w[, D := get(arms[2]) - get(arms[1])]
  e <- data.table::dcast(ex[arm %in% arms], test + interval + from + to ~ arm, value.var = "excess")
  e[, diff := get(arms[2]) - get(arms[1])]
  ad <- merge(e[, c(k, "diff"), with = FALSE],
              w[, .(diff_lo = stats::quantile(D, .025, na.rm = TRUE), diff_hi = stats::quantile(D, .975, na.rm = TRUE),
                    diff_se = stats::sd(D, na.rm = TRUE)), by = k], by = k)
  ad[, p := 2 * stats::pnorm(-abs(diff / diff_se))]
  list(ex = ex, arm = ad, pairs = pr)
}
