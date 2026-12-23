# Stage 5b: sensitivity analyses (a)-(f) for the primary outcomes under both
# primary nulls, with combined bootstrap + simulation intervals.
#   (a)-(e): the same modification is applied to observed and simulated data.
#   (f): inverse-probability-of-attrition weights re-weight the observed data;
#        expected values are those of the primary analysis (the simulated
#        dropout already reproduces observed attrition). The weight model is
#        re-estimated inside every bootstrap replicate.
#   (d) FPG + HbA1c combined 0->24 is a secondary analysis: no Holm adjustment.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "07_sensitivity")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
basecov <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_baseline.rds"))[, .(id, age, sex, bmi)]
sims <- readRDS(file.path(cfg$paths$outputs, "data", "sim_summaries.rds"))
arms <- unlist(cfg$arms)
nulls <- c(grep("^primary_", unique(sims$tm$null), value = TRUE), cfg$null_c$name)
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
keep_tests <- c(unlist(cfg$primary$tests), "fpg_hba1c", unlist(cfg$exploratory_tests))

run <- function(name, obs_long, vis, sim_tm, tmf = function(d) transition_matrices(with_overall(d), vis)) {
  obs <- tmf(obs_long)
  boot <- cluster_bootstrap(obs_long, cfg$n_boot, tmf)
  rbindlist(lapply(nulls, function(nl) {
    r <- analyse_excess(obs, boot, sim_tm[null == nl], arms)
    m <- merge(r$ex[arm == "overall"], r$arm, by = c("test", "interval", "from", "to"))
    m[paste(from, to) %in% prim[, paste(from, to)] & test %in% keep_tests][, `:=`(variant = name, null = nl)]
  }))
}

variants <- sensitivity_variants(cfg)
out <- rbindlist(lapply(names(variants), function(nm) {
  x <- variants[[nm]](long)
  run(nm, x$data, x$visits, sims$sens[variant == nm])
}))
ipaw_tm <- function(d) {   # weights refit on every (resampled) dataset
  cv <- unique(d[, .(id, arm)])[, oid := sub("#.*$", "", id)]
  cv <- merge(cv, basecov, by.x = "oid", by.y = "id")[, oid := NULL]
  transition_matrices(with_overall(ipaw_weights(d, cv, cfg$sensitivity$f_ipaw_rhs)), unlist(cfg$visits))
}
out <- rbind(out, run("f_ipaw", long, unlist(cfg$visits), sims$tm, ipaw_tm), fill = TRUE)
out[, role := fcase(test %in% unlist(cfg$primary$tests), "primary",
                    test == "fpg_hba1c", cfg$sensitivity$d_label, default = "exploratory")]
out[, exploratory := role != "primary"]
out[, null_label := unlist(cfg$null_labels)[null]]
out[role == "primary", p_holm := p.adjust(p, "holm"), by = .(variant, null)]
fwrite(out, file.path(cfg$paths$outputs, "tables", "sensitivity.csv"))
writeLines(c("Note: Holm adjustment is applied within each sensitivity analysis and null across the 8 primary",
             "comparisons (HbA1c and FPG; reversion and progression; 0->12 and 12->24). (d) FPG + HbA1c",
             "combined 0->24 is a secondary analysis and is not Holm-adjusted. 2hPG results are exploratory",
             "and unadjusted."), file.path(cfg$paths$outputs, "tables", "sensitivity_note.txt"))

base <- fread(file.path(cfg$paths$outputs, "tables", "primary_outcomes.csv"))[, .(null, test, interval, transition, base = vs_noise)]
s <- out[, .(variant, null, test, interval, transition = paste(from, "->", to), obs = round(obs_pct, 1),
             exp = round(exp_pct, 1), excess = sprintf("%+.1f [%+.1f, %+.1f]", excess, excess_lo, excess_hi),
             vs_noise, arm_diff = sprintf("%+.1f", diff), p_holm = signif(p_holm, 2), exploratory)]
s <- merge(s, base, by = c("null", "test", "interval", "transition"), all.x = TRUE)
s[, changed := !is.na(base) & base != vs_noise]
cat("\n== SENSITIVITY ==\n")
print(s[null == "primary_A" & exploratory == FALSE][order(variant, test, transition, interval)], nrows = 200)
cat("Combined FPG+HbA1c 0->24 (d):\n"); print(s[test == "fpg_hba1c"])
cat("Classification changes vs primary (both nulls):\n"); print(s[changed == TRUE])
cat("Smallest Holm p:", min(out$p_holm, na.rm = TRUE), "\n")
