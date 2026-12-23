# Paper tables (CSV, .docx, LaTeX booktabs) in outputs/tables/paper/.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "11_tables")
td <- file.path(cfg$paths$outputs, "tables"); pd <- file.path(td, "paper"); dir.create(pd, showWarnings = FALSE)
lab <- unlist(cfg$null_labels); visits <- unlist(cfg$visits)
nn <- c(primary_A = "A", primary_B = "B", published_C = "C", published_CLT_L1 = "C-LT L1", published_CLT_L2 = "C-LT L2",
        uncorrected_A = "uncorrected A", uncorrected_B = "uncorrected B")
ci <- function(x, lo, hi, d = 1, sign = "") sprintf(paste0("%", sign, ".", d, "f [%", sign, ".", d, "f, %", sign, ".", d, "f]"), x, lo, hi)
NULL_NOTE <- paste("Nulls A and B: each person fluctuates around a stable personal level plus population drift, with within-person",
  "variability estimated from the data (B: AR(1) residuals). Null C (secondary, added after calibration): true level fixed apart",
  "from drift, wobble equal to published short-term test and biological variation. Excess = observed - expected; the 95%",
  "interval pairs each cluster-bootstrap replicate with a simulated trial. Excess over A/B would indicate sustained individual",
  "change; excess over C = transitions beyond short-term wobble. Flags: 'at-risk denominator misfit' = the null's 12-24m",
  "at-risk count misses the observed; '12m diagnoses overpredicted' = the null overpredicts 12m glucose diagnoses, so a",
  "'below' result may reflect null misfit.")

# ---- T1 baseline by arm
b <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_baseline.rds"))
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
ms <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
np <- function(x) sprintf("%d (%.1f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
arms <- unlist(cfg$arms)
t1 <- rbindlist(lapply(c(arms, "overall"), function(a) {
  x <- if (a == "overall") b else b[arm == a]
  st <- long[visit == visits[1] & (a == "overall" | arm == a)]
  data.table(arm = a, characteristic = c("n", "Age, years, mean (SD)", "Male, n (%)", "IDRS, mean (SD)", "Waist, cm, mean (SD)",
    "BMI, kg/m2, mean (SD)", "HbA1c, %, mean (SD)", "FPG, mg/dL, mean (SD)", "2hPG, mg/dL, mean (SD)",
    paste0(rep(c("HbA1c", "FPG", "2hPG"), each = 3), ": ", rep(STAGES, 3), ", n (%)")),
    value = c(nrow(x), ms(x$age), np(x$sex == "male"), ms(x$idrs), ms(x$waist), ms(x$bmi), ms(x$hba1c), ms(x$fpg), ms(x$ohpg),
      unlist(lapply(c("hba1c", "fpg", "ohpg"), function(t) sapply(STAGES, function(s) np(st[test == t, stage == s]))))))
}))
t1 <- dcast(t1, characteristic ~ arm, value.var = "value")[match(unique(t1$characteristic), characteristic)]
write_table(t1, "Table1_baseline", "Table 1. Baseline characteristics by arm",
            "Stages by ADA cut-points at baseline; percentages of people with that test.", pd)

# ---- T2 primary outcomes under A, B, C
po <- fread(file.path(td, "primary_outcomes.csv"))
fmt_po <- function(d) d[, .(Test = toupper(test), Transition = sub("prediabetes -> ", "prediabetes to ", transition), Interval = interval,
  Null = nn[null], `Observed % (n/N)` = sprintf("%.1f (%d/%d)", obs_pct, as.integer(obs_n), as.integer(obs_row_n)),
  `Expected % [95%]` = ci(exp_pct, exp_lo, exp_hi), `Excess [95%]` = ci(excess, excess_lo, excess_hi, sign = "+"),
  `vs noise` = vs_noise, Flag = misfit_flag, `Arm difference [95%]` = ci(arm_diff, arm_diff_lo, arm_diff_hi, sign = "+"),
  `Holm p` = signif(p_holm, 2), Label = lab[null])][order(Test, Transition, Interval, Null)]
write_table(fmt_po(po[null %in% c("primary_A", "primary_B", "published_C")]), "Table2_primary_outcomes",
  "Table 2. Primary outcomes: observed vs expected transitions under Nulls A, B (primary) and C (secondary, added after calibration)",
  paste(NULL_NOTE, "Arm difference = intervention minus control excess; Holm across the 8 primary comparisons within each null."), pd)

# ---- T3 variance decomposition and tipping points
vd <- fread(file.path(td, "variance_decomposition.csv"))
tp <- fread(file.path(td, "tipping_point.csv")); cmp <- fread(file.path(td, "tipping_point_comparators.csv"))
write_table(list(
  `Variance decomposition` = vd[, .(Test = toupper(test), Scale = scale, `Within-person variance [95%]` = ci(within_var, within_lo, within_hi, 4),
    `Published short-term share [95%]` = ci(100 * share_published, 100 * share_lo, 100 * share_hi, 0), `Remainder [95%]` = ci(remainder_var, rem_lo, rem_hi, 4))],
  `Tipping points (Null C)` = tp[, .(Test = toupper(test), Cell = paste(sub("prediabetes", "prediabetes to", from), to, interval),
    `Current CV %` = round(100 * current_cv, 2), `Tipping CV %` = round(100 * tipping_cv, 2), Ratio = round(ratio, 2), Note = note)],
  Comparators = cmp[, .(Test = toupper(test), Comparator = comparator, `CV %` = round(100 * cv, 2), Role = role, Source = source)]),
  "Table3_variance_tipping", "Table 3. Within-person variance explained by published short-term variability, and Null C tipping points",
  paste("Within-person variance across visits after removing visit means; cluster-bootstrap intervals. Tipping CV = smallest",
        "within-person total CV on the grid at which the excess interval includes 0 (n_sims =", cfg$tipping$n_sims, ")."), pd)

# ---- T4 reverters
rv <- fread(file.path(td, "reverters_later_risk.csv")); rva <- fread(file.path(td, "reverters_later_risk_by_arm.csv"))
fmt_rv <- function(d) d[, .(Arm = arm, Test = toupper(test), `Reverters: events/n` = sprintf("%d/%d", as.integer(d_rev), as.integer(n_rev)),
  `Stayers: events/n` = sprintf("%d/%d", as.integer(d_stay), as.integer(n_stay)), `Low information` = low_information,
  `RR [95% CI]` = ci(rr, rr_lo, rr_hi, 2), `RD [95% CI]` = ci(rd, rd_lo, rd_hi, 3, "+"), Null = nn[null],
  `Simulated RR` = ci(sim_rr_median, sim_rr_lo, sim_rr_hi, 2), `RR inside` = rr_inside,
  `Simulated RD` = ci(sim_rd_median, sim_rd_lo, sim_rd_hi, 3, "+"), `RD inside` = rd_inside)][order(Test, Arm, Null)]
RV_NOTE <- paste("People prediabetic at baseline and undiagnosed at 12 months; diabetes at 24 months by the same test. Low information:",
  "fewer than", cfg$reverters$min_events, "events in a group. If a null with no lasting change reproduces the reverters' lower risk,",
  "that lower risk is explained by who reverts, not by lasting improvement. Secondary analysis (added); 2hPG exploratory.")
write_table(fmt_rv(rv), "Table4_reverters", "Table 4. Reverters' later risk of diabetes compared with no-change nulls", RV_NOTE, pd)

# ---- Supplement
s1 <- fread(file.path(td, "S1_calibration.csv"))
write_table(s1, "TableS1_calibration", "Table S1. Calibration of the null models (54 statistics per null)",
            paste("Cells: simulated median [95% interval], in/OUT = observed inside/outside.", NULL_NOTE), pd)
se <- fread(file.path(td, "sensitivity.csv"))[role != "exploratory"]
s2 <- rbind(se[, .(Analysis = variant, Test = toupper(test), Transition = paste(from, "to", to), Interval = interval, Null = nn[null],
  `Observed %` = round(obs_pct, 1), `Expected %` = round(exp_pct, 1), `Excess [95%]` = ci(excess, excess_lo, excess_hi, sign = "+"),
  `vs noise` = vs_noise, `Arm difference` = sprintf("%+.1f", diff), `Holm p` = signif(p_holm, 2), Role = role)],
  po[grepl("CLT", null), .(Analysis = "C-LT (long-term HbA1c CVA)", Test = toupper(test), Transition = sub(" -> ", " to ", transition),
  Interval = interval, Null = nn[null], `Observed %` = round(obs_pct, 1), `Expected %` = round(exp_pct, 1),
  `Excess [95%]` = ci(excess, excess_lo, excess_hi, sign = "+"), `vs noise` = vs_noise, `Arm difference` = sprintf("%+.1f", arm_diff),
  `Holm p` = signif(p_holm, 2), Role = "sensitivity (secondary)")])
write_table(s2[order(Analysis, Test, Transition, Interval, Null)], "TableS2_sensitivity",
  "Table S2. Sensitivity analyses (a), (a2), (b)-(f) and Null C-LT for the primary outcomes",
  paste("(a) 2hPG < 54 mg/dL removed; (a2) whole OGTT visit removed when 2hPG < 54; (b) WHO FPG cut-off 110; (c) values within",
  "+/-0.1% HbA1c or +/-3 mg/dL of a cut-point removed; (d) FPG + HbA1c combined 0-24m, secondary, not Holm-adjusted; (e) people",
  "with baseline HbA1c >= 6.5 removed from HbA1c; (f) inverse-probability-of-attrition weights refitted in every bootstrap",
  "replicate; C-LT: Null C with the long-term D-10 HbA1c analytical CV (both QC levels)."), pd)
s3 <- fread(file.path(td, "ohpg_exploratory.csv"))
write_table(s3[, .(Interval = interval, Transition = paste(from, "to", to), Null = nn[null], `Observed %` = round(obs_pct, 1),
  `Expected %` = ci(exp_pct, exp_lo, exp_hi), `Excess [95%]` = ci(excess, excess_lo, excess_hi, sign = "+"), `vs noise` = vs_noise,
  `Arm difference [95%]` = ci(diff, diff_lo, diff_hi, sign = "+"), `p (unadjusted)` = signif(p, 2))][order(Interval, Transition, Null)],
  "TableS3_2hPG_exploratory", "Table S3. 2hPG transitions (exploratory, unadjusted)",
  paste("2hPG at 12-24m excludes the", long[missing_by_design == TRUE, uniqueN(id)], "people with no 24m OGTT by design.", NULL_NOTE), pd)
write_table(fmt_rv(rva), "TableS4_reverters_by_arm", "Table S4. Reverters' later risk by arm", RV_NOTE, pd)
ch <- fread(file.path(td, "classification_nsub_vs_nfull.csv"))
write_table(ch[changed == TRUE, .(Null = nn[null], Arm = arm, Test = toupper(test), Interval = interval, Transition = paste(from, "to", to),
  `At 200` = class_sub, `At 1,000` = class_full, `Excess [95%] at 1,000` = ci(excess_full, lo_full, hi_full, sign = "+"))][order(Null, Arm, Test)],
  "TableS5_200_vs_1000", sprintf("Table S5. Cells whose classification differs between %d and %d simulations", cfg$n_sims_compare, cfg$n_sims),
  sprintf("%d of %d cells (all arms, all tests, all nulls) changed. The first %d simulations are exactly a %d-simulation run (per-simulation seeds).",
          ch[changed == TRUE, .N], nrow(ch), cfg$n_sims_compare, cfg$n_sims_compare), pd)
cat("tables written:", length(list.files(pd, "\\.docx$")), "docx\n")
