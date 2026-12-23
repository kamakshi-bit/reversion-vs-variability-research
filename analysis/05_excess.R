# Stage 4: excess transitions per cell / test / interval / null, arm
# comparison, and null validation. The null is fluctuation around a stable
# personal level plus population drift; excess would indicate sustained
# individual change. Intervals combine bootstrap and simulation uncertainty.
source("R/utils.R"); source_all()
library(data.table)
cfg <- load_config(); log_run(cfg, "05_excess")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
sims <- readRDS(file.path(cfg$paths$outputs, "data", "sim_summaries.rds"))
visits <- unlist(cfg$visits); tdir <- file.path(cfg$paths$outputs, "tables")
arms <- unlist(cfg$arms); i2 <- paste0(visits[2], "->", visits[3])

obs <- transition_matrices(with_overall(long), visits)
boot <- cluster_bootstrap(long, cfg$n_boot, function(d) transition_matrices(with_overall(d), visits))
saveRDS(boot, file.path(cfg$paths$outputs, "data", "boot_observed_tm.rds"))
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
is_prim <- function(x) x$test %in% unlist(cfg$primary$tests) & paste(x$from, x$to) %in% prim[, paste(from, to)]

# ---- validation (not used for calibration)
obs_mbd <- long[, .(observed = uniqueN(id[mbd_group])), by = arm][, rbind(.SD, data.table(arm = "overall", observed = sum(observed)))]
val_mbd <- merge(sims$mbd[, .(sim_mean = mean(n_12m_glucose_diagnosis), sim_lo = quantile(n_12m_glucose_diagnosis, .025),
                              sim_hi = quantile(n_12m_glucose_diagnosis, .975)), by = .(null, arm)], obs_mbd, by = "arm")
val_mbd[, stat := "n_12m_glucose_diagnosis"]
den <- function(x) x[arm == "overall" & interval == i2 & from == "prediabetes" & to == "normal", .(test, row_n)]
val_den <- merge(sims$tm[arm == "overall" & interval == i2 & from == "prediabetes" & to == "normal",
                         .(sim_mean = mean(row_n), sim_lo = quantile(row_n, .025), sim_hi = quantile(row_n, .975)), by = .(null, test)],
                 den(obs)[, .(test, observed = row_n)], by = "test")
val_den[, stat := paste0("at_risk_prediabetes_", i2)]
val <- rbind(val_mbd[arm == "overall", .(null, stat, test = "fpg|ohpg", observed, sim_mean, sim_lo, sim_hi)],
             val_den[, .(null, stat, test = as.character(test), observed, sim_mean, sim_lo, sim_hi)])
val[, fit := fcase(observed < sim_lo, "null overpredicts", observed > sim_hi, "null underpredicts", default = "ok")]
fwrite(val, file.path(tdir, "null_validation.csv"))

res <- lapply(unique(sims$tm$null), function(nl) {
  r <- analyse_excess(obs, boot, sims$tm[null == nl], arms)
  r$ex[, null := nl]; r$arm[, null := nl]
  r$arm[, primary := is_prim(r$arm)]
  r$arm[primary == TRUE, p_holm := p.adjust(p, "holm")]
  r
})
ex <- rbindlist(lapply(res, `[[`, "ex")); ad <- rbindlist(lapply(res, `[[`, "arm"))
ex[, spec := unlist(cfg$null_labels)[null]]; ad[, spec := unlist(cfg$null_labels)[null]]
# A "below noise" progression cell is flagged when the null overpredicts 12m
# diagnoses; any 12->24 cell is flagged when its at-risk denominator misfits.
over_mbd <- val[stat == "n_12m_glucose_diagnosis" & fit == "null overpredicts", null]
bad_den <- val[grepl("^at_risk", stat) & fit != "ok", .(null, test)]
ex[, misfit_flag := ""]
ex[null %in% over_mbd & to == "diabetes" & from != "diabetes" & vs_noise == "below", misfit_flag := "12m diagnoses overpredicted"]
ex[bad_den, on = .(null, test), misfit_flag := fifelse(interval == i2 & from == "prediabetes",
                                                       trimws(paste(misfit_flag, "at-risk denominator misfit")), misfit_flag)]
fwrite(ex, file.path(tdir, "excess_all_cells.csv"))

# Classification at the first n_sims_compare simulations vs all n_sims (Table S5).
# Simulations have per-simulation seeds, so the first 200 are exactly a 200-run.
nsub <- cfg$n_sims_compare
if (!is.null(nsub) && nsub < cfg$n_sims) {
  sub <- rbindlist(lapply(unique(sims$tm$null), function(nl)
    analyse_excess(obs, boot, sims$tm[null == nl & sim <= nsub], arms)$ex[, null := nl]))
  ch <- merge(ex[, .(null, arm, test, interval, from, to, excess_full = excess, lo_full = excess_lo, hi_full = excess_hi, class_full = vs_noise)],
              sub[, .(null, arm, test, interval, from, to, lo_sub = excess_lo, hi_sub = excess_hi, class_sub = vs_noise)],
              by = c("null", "arm", "test", "interval", "from", "to"))
  ch[, changed := class_full != class_sub]
  fwrite(ch, file.path(tdir, "classification_nsub_vs_nfull.csv"))
  record_numbers(cfg, n_cells_changed_200_vs_1000 = ch[changed == TRUE, .N], n_cells_compared = nrow(ch))
}
fwrite(ad, file.path(tdir, "arm_comparison_all_cells.csv"))

pt <- merge(ex[arm == "overall" & is_prim(ex)],
            ad[primary == TRUE, .(null, test, interval, from, to, diff, diff_lo, diff_hi, p, p_holm)],
            by = c("null", "test", "interval", "from", "to"))
pt <- pt[, .(spec, null, test, interval, transition = paste(from, "->", to), obs_n, obs_row_n,
             obs_pct, exp_pct, exp_lo, exp_hi, excess, excess_lo, excess_hi, vs_noise, misfit_flag,
             arm_diff = diff, arm_diff_lo = diff_lo, arm_diff_hi = diff_hi, p, p_holm)]
fwrite(pt[!grepl("uncorrected", spec)], file.path(tdir, "primary_outcomes.csv"))   # A, B and C
fwrite(pt[grepl("uncorrected", spec)], file.path(tdir, "primary_outcomes_uncorrected_sensitivity.csv"))
expl <- merge(ex[arm == "overall" & test %in% unlist(cfg$exploratory_tests) & from == "prediabetes" & to != "prediabetes"],
              ad[, .(null, test, interval, from, to, diff, diff_lo, diff_hi, p)], by = c("null", "test", "interval", "from", "to"))
fwrite(expl, file.path(tdir, "ohpg_exploratory.csv"))

nums <- list()
for (r in seq_len(nrow(pt))) {
  x <- pt[r]; tag <- sprintf("%s_%s_%s_%s", x$null, x$test, if (grepl("normal$", x$transition)) "rev" else "prog",
                             gsub("->", "_", x$interval))
  nums[[paste0("exp_", tag)]] <- list(value = round(x$exp_pct, 2), lo = round(x$exp_lo, 2), hi = round(x$exp_hi, 2))
  nums[[paste0("excess_", tag)]] <- list(value = round(x$excess, 2), lo = round(x$excess_lo, 2), hi = round(x$excess_hi, 2))
  nums[[paste0("armdiff_", tag)]] <- list(value = round(x$arm_diff, 2), lo = round(x$arm_diff_lo, 2),
                                          hi = round(x$arm_diff_hi, 2), p = signif(x$p, 3), p_holm = signif(x$p_holm, 3))
}
for (r in seq_len(nrow(val))) nums[[sprintf("validation_%s_%s_%s", val$null[r], val$stat[r], val$test[r])]] <-
  list(observed = val$observed[r], sim = round(val$sim_mean[r], 1), lo = val$sim_lo[r], hi = val$sim_hi[r])
do.call(record_numbers, c(list(cfg), nums))

cat("\n== STAGE 4 (n_sims =", cfg$n_sims, ", n_boot =", cfg$n_boot, ") ==\n")
cat("Validation:\n"); print(val, digits = 4)
f <- function(d) print(d[, .(null, test, interval, transition, obs = sprintf("%.1f (%d/%d)", obs_pct, as.integer(obs_n), as.integer(obs_row_n)),
  expected = sprintf("%.1f [%.1f, %.1f]", exp_pct, exp_lo, exp_hi),
  excess = sprintf("%+.1f [%+.1f, %+.1f]", excess, excess_lo, excess_hi), vs_noise, misfit_flag,
  arm_diff = sprintf("%+.1f [%+.1f, %+.1f]", arm_diff, arm_diff_lo, arm_diff_hi), p = signif(p, 2), p_holm = signif(p_holm, 2))][order(test, transition, interval, null)])
cat("PRIMARY + SECONDARY (C):\n"); f(pt[!grepl("uncorrected", spec)]); cat("UNCORRECTED (sensitivity):\n"); f(pt[grepl("uncorrected", spec)])
cat("2hPG exploratory:\n")
print(expl[, .(null, interval, to, obs = round(obs_pct, 1), excess = sprintf("%+.1f [%+.1f, %+.1f]", excess, excess_lo, excess_hi), vs_noise, arm_diff = round(diff, 1), p = signif(p, 2))])
cat("Cells not consistent with noise (overall):\n")
print(ex[arm == "overall" & vs_noise != "consistent", .N, by = .(null, vs_noise)])
