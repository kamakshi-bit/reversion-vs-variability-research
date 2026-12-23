# Stage 2: observed transitions, cumulative progression, attrition, agreement.
source("R/utils.R"); source_all()
library(data.table)
cfg <- load_config(); log_run(cfg, "02_observed")
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
visits <- unlist(cfg$visits)
tdir <- file.path(cfg$paths$outputs, "tables")

# Missing-by-design 24m 2hPG values are NA, so those people drop out of 2hPG
# 12->24 pairs automatically; FPG/HbA1c pairs are kept. Counted separately below.
lo <- with_overall(long)
tm <- transition_matrices(lo, visits)
fwrite(tm, file.path(tdir, "transitions_observed.csv"))

# Leaving diabetes, split by referral. Only people diagnosed by glucose at 12m
# were referred, so only their 12->24 exits are treatment-affected. People
# diabetic by HbA1c alone at baseline passed the glucose entry test, were never
# referred, and their exits are ordinary transitions.
od <- transition_matrices(with_overall(long), visits, by = c("arm", "test", "referred"))[from == "diabetes"]
od[, affected_by_treatment_after_referral := referred & interval == paste0(visits[2], "->", visits[3])]
fwrite(od, file.path(tdir, "transitions_out_of_diabetes.csv"))
bh <- transition_matrices(with_overall(long[base_hba1c_diab == TRUE & test == "hba1c"]), visits)[from == "diabetes"]
fwrite(bh, file.path(tdir, "transitions_baseline_hba1c_diabetes.csv"))
mbd_excluded <- long[missing_by_design == TRUE, .N, by = arm]
fwrite(mbd_excluded, file.path(tdir, "ohpg_12_24_missing_by_design.csv"))

cp <- cumulative_progression(lo, visits)
fwrite(cp, file.path(tdir, "cumulative_progression.csv"))

att <- attrition_table(lo, visits[1])
fwrite(att, file.path(tdir, "attrition.csv"))

kp <- kappa_table(long); fwrite(kp, file.path(tdir, "kappa.csv"))
ov <- prediabetes_overlap(long); fwrite(ov, file.path(tdir, "prediabetes_overlap.csv"))
ra <- rbindlist(lapply(seq_len(length(visits) - 1), function(i)
  reverter_agreement(long, visits[i], visits[i + 1], "hba1c", "fpg")))
fwrite(ra, file.path(tdir, "hba1c_reverters_fpg_normal.csv"))

rev <- tm[arm == "overall" & from == "prediabetes" & to == "normal"]
prog <- tm[arm == "overall" & from == "prediabetes" & to == "diabetes"]
nums <- list()
for (r in seq_len(nrow(rev))) nums[[sprintf("obs_rev_%s_%s", rev$test[r], gsub("->", "_", rev$interval[r]))]] <- round(rev$pct[r], 2)
for (r in seq_len(nrow(prog))) nums[[sprintf("obs_prog_%s_%s", prog$test[r], gsub("->", "_", prog$interval[r]))]] <- round(prog$pct[r], 2)
for (r in seq_len(nrow(kp))) nums[[sprintf("kappa_%s_%s_v%s", kp$test_a[r], kp$test_b[r], kp$visit[r])]] <- round(kp$kappa[r], 3)
for (r in seq_len(nrow(cp[arm == "overall"]))) nums[[paste0("cum_prog_", cp[arm == "overall"]$test[r])]] <- round(cp[arm == "overall"]$pct[r], 2)
for (r in which(bh$arm == "overall")) nums[[sprintf("basediab_hba1c_%s_to_%s", gsub("->", "_", bh$interval[r]), bh$to[r])]] <- list(n = bh$n[r], of = bh$row_n[r], pct = round(bh$pct[r], 2))
do.call(record_numbers, c(list(cfg), nums))

cat("\n== CHECKPOINT 2 ==\n")
cat("Kappa:\n"); print(kp)
cat("Observed prediabetes -> normal (overall):\n"); print(rev[, .(test, interval, n, row_n, pct = round(pct, 1))])
cat("Observed prediabetes -> diabetes (overall):\n"); print(prog[, .(test, interval, n, row_n, pct = round(pct, 1))])
cat("Cumulative progression 0->24:\n"); print(cp[, .(arm, test, n_progressed, n, pct = round(pct, 1))])
cat("2hPG 12->24 excluded as missing by design:\n"); print(mbd_excluded)
cat("Baseline HbA1c-only diabetics, HbA1c transitions (ordinary, overall):\n"); print(bh[arm == "overall", .(interval, to, n, row_n, pct = round(pct, 1))])
cat("Exits from diabetes, treatment-affected (referred, 12->24, overall):\n"); print(od[arm == "overall" & affected_by_treatment_after_referral == TRUE, .(test, to, n, row_n)])
cat("Attrition (overall):\n"); print(att[arm == "overall", .(test, visit, base_stage, n, n_missing, pct = round(pct_missing, 1), p = signif(p_chisq_by_base_stage, 2))])
cat("HbA1c reverters also FPG-normal:\n"); print(ra)
cat("Prediabetes overlap at baseline:\n"); print(ov[visit == 0])
