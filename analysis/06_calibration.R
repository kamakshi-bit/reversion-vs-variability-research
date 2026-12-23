# Stage 5a: calibration of each null. Observed statistics vs the simulated
# 95% interval: progression, normal -> prediabetes, back-and-forth over three
# visits, follow-up value quantiles among baseline-prediabetic people, and
# between-visit correlations.
source("R/utils.R"); source_all()
library(data.table)
cfg <- load_config(); log_run(cfg, "06_calibration")
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
sims <- readRDS(file.path(cfg$paths$outputs, "data", "sim_summaries.rds"))
visits <- unlist(cfg$visits)

obs <- calibration_stats(copy(long), visits, unlist(cfg$calibration_probs))
cal <- calibration_compare(obs, sims$calib)
cal[, direction := fcase(observed < sim_lo, "observed below", observed > sim_hi, "observed above", default = "inside")]
fwrite(cal, file.path(cfg$paths$outputs, "tables", "calibration.csv"))

# Supplement table: the 54 statistics per null.
s1 <- dcast(cal[, .(test, stat, observed = signif(observed, 3), null,
                    cell = sprintf("%.3g [%.3g, %.3g] %s", sim_median, sim_lo, sim_hi, fifelse(outside, "OUT", "in")))],
            test + stat + observed ~ null, value.var = "cell")
fwrite(s1, file.path(cfg$paths$outputs, "tables", "S1_calibration.csv"))
note <- paste("Cells: simulated median [95% interval] and whether the observed value is inside the interval.",
  "Nulls A and B: each person fluctuates around a stable personal level plus population drift, with",
  "within-person variability estimated from the data (B adds AR(1) residual correlation).",
  "Null C: each person's true level is fixed apart from population drift, and wobble equals published",
  "short-term test and biological variation; excess under C = transitions beyond short-term wobble.",
  "Departures from a null indicate sustained individual change or null misfit.")
writeLines(c("# Supplementary Table S1. Calibration of the no-true-change nulls", "",
             knitr_free_md(s1), "", note), file.path(cfg$paths$outputs, "tables", "S1_calibration.md"))

# Variance decomposition: observed within-person variance across visits vs the
# published short-term variability fixed in Null C (cluster-bootstrap 95% CI).
np <- readRDS(file.path(cfg$paths$outputs, "data", "null_params.rds"))$params
pC <- np[[cfg$null_c$name]]
fd <- to_model_scale(long[on_med == FALSE], pC$log_tests)
wv <- function(d) d[, .(within_var = within_person_variance(.SD)), by = test]
set.seed(cfg$seed)
vd <- wv(fd)
vb <- cluster_bootstrap(fd, cfg$n_boot, wv)
vd[, published_var := pC$sd_e[as.character(test)]^2]
vb[, published_var := pC$sd_e[as.character(test)]^2]
for (x in list(vd, vb)) x[, `:=`(share_published = published_var / within_var, remainder_var = within_var - published_var)]
vd <- merge(vd, vb[, .(within_lo = quantile(within_var, .025), within_hi = quantile(within_var, .975),
                       share_lo = quantile(share_published, .025), share_hi = quantile(share_published, .975),
                       rem_lo = quantile(remainder_var, .025), rem_hi = quantile(remainder_var, .975)), by = test], by = "test")
vd[, scale := fifelse(test %in% pC$log_tests, "log", "raw (%)")]
fwrite(vd, file.path(cfg$paths$outputs, "tables", "variance_decomposition.csv"))
do.call(record_numbers, c(list(cfg), setNames(lapply(seq_len(nrow(vd)), function(i)
  list(value = round(vd$share_published[i], 3), lo = round(vd$share_lo[i], 3), hi = round(vd$share_hi[i], 3))),
  paste0("share_within_var_published_", vd$test))))
cat("\n== VARIANCE DECOMPOSITION ==\n"); print(vd, digits = 3)
summ <- cal[, .(n_stats = .N, n_outside = sum(outside)), by = null][, pct_outside := round(100 * n_outside / n_stats, 1)]
summ_test <- dcast(cal[, .(n_outside = sum(outside), n = .N), by = .(null, test)], null ~ test,
                   value.var = c("n_outside", "n"))
fwrite(summ, file.path(cfg$paths$outputs, "tables", "calibration_summary.csv"))
do.call(record_numbers, c(list(cfg), setNames(lapply(seq_len(nrow(summ)), function(i)
  list(outside = summ$n_outside[i], of = summ$n_stats[i])), paste0("calibration_outside_", summ$null))))

cat("\n== CALIBRATION ==\n"); print(summ); print(summ_test)
cat("Outside the interval, primary nulls:\n")
print(cal[outside == TRUE & grepl("primary", null), .(null, test, stat, observed = signif(observed, 3),
        sim = sprintf("%.3g [%.3g, %.3g]", sim_mean, sim_lo, sim_hi), direction)][order(test, stat, null)])
