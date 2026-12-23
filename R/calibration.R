# Calibration statistics of a null: computed identically on observed and
# simulated long tables, then compared (observed vs simulated 95% interval).

#' Calibration statistics for one dataset.
#' @param dt Staged long table (overall, no arm split). @param visits Visit values.
#' @param probs Quantiles of follow-up values among baseline-prediabetic people.
#' @return data.table stat, test, value.
calibration_stats <- function(dt, visits, probs) {
  tm <- transition_matrices(data.table::copy(dt)[, arm := "overall"], visits)
  cells <- tm[(from == "prediabetes" & to == "diabetes") | (from == "normal" & to == "prediabetes"),
              .(stat = paste0("pct_", from, "_to_", to, "_", interval), test, value = pct)]
  w <- data.table::dcast(dt, id + test ~ visit, value.var = "stage")
  v <- as.character(visits)
  bf <- w[stats::complete.cases(w[, ..v]),
          .(stat = "pct_back_and_forth", value = 100 * mean(get(v[1]) == get(v[3]) & get(v[2]) != get(v[1]))), by = test]
  base_pre <- dt[visit == visits[1] & stage == "prediabetes", .(id, test)]
  fu <- dt[base_pre, on = .(id, test)][visit != visits[1] & !is.na(value)]
  qs <- fu[, .(stat = paste0("q", 100 * probs, "_value_", visit, "_if_base_prediabetes"),
               value = stats::quantile(value, probs, names = FALSE)), by = .(test, visit)][, visit := NULL]
  wv <- data.table::dcast(dt, id + test ~ visit, value.var = "value")
  pairs <- utils::combn(v, 2, simplify = FALSE)
  co <- data.table::rbindlist(lapply(pairs, function(pr)
    wv[, .(stat = paste0("cor_", pr[1], "_", pr[2]), value = stats::cor(get(pr[1]), get(pr[2]), use = "complete.obs")), by = test]))
  data.table::rbindlist(list(cells, bf, qs, co), use.names = TRUE)
}

#' Compare observed calibration statistics with simulated intervals.
#' @param obs calibration_stats on observed data. @param sims Same with null, sim columns.
calibration_compare <- function(obs, sims) {
  s <- sims[, .(sim_median = stats::median(value, na.rm = TRUE), sim_mean = mean(value, na.rm = TRUE), sim_lo = stats::quantile(value, .025, na.rm = TRUE),
                sim_hi = stats::quantile(value, .975, na.rm = TRUE)), by = .(null, test, stat)]
  m <- merge(s, obs[, .(test, stat, observed = value)], by = c("test", "stat"))
  m[, outside := observed < sim_lo | observed > sim_hi][]
}
