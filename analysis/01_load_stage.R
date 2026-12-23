# Stage 1: load K-DPP, stage every test at every visit, add flags, check
# against the trial's own stage coding. Writes outputs/data/kdpp_long.rds.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "01_load_stage")
unlink(cfg$paths$numbers_json)   # numbers.json is rebuilt from scratch on every full run

w    <- kdpp_read_wide(cfg)
long <- add_stage(kdpp_to_long(w, cfg), cfg$staging)
long <- kdpp_add_flags(long)

# --- check against trial coding (on values only: the trial codes ignore medication)
nomed <- modifyList(cfg$staging, list(medication_means_diabetes = FALSE))
chk <- dcast(add_stage(copy(long), nomed), id + visit ~ test, value.var = "stage")
chk <- merge(chk, kdpp_trial_codes(w, cfg), by = c("id", "visit"))
chk[, ours_hba1c := c(normal = "Normal", prediabetes = "Prediabetes", diabetes = "Diabetes")[as.character(hba1c)]]
chk[, ours_glyc := fcase(fpg == "diabetes" | ohpg == "diabetes", "diabetes",
                         ohpg == "prediabetes", "IGT",
                         fpg == "prediabetes" & ohpg == "normal", "IFG",
                         fpg == "normal" & ohpg == "normal", "NGT", default = NA_character_)]
mm_h <- chk[, .(mismatch = sum(!mapply(identical, ours_hba1c, hba1cada))), by = visit]
mm_g <- chk[, .(mismatch = sum(!mapply(identical, ours_glyc, glycemiaADA))), by = visit]

st <- dcast(long, id + visit ~ test, value.var = "stage")
complete <- long[!is.na(stage), .(n = uniqueN(visit)), by = .(id, test)][n == 3, .N, by = test]
b <- st[visit == 0]
base_pre <- c(sapply(cfg$tests, function(t) sum(b[[t]] == "prediabetes", na.rm = TRUE)),
              all3 = b[, sum(hba1c == "prediabetes" & fpg == "prediabetes" & ohpg == "prediabetes", na.rm = TRUE)])
n_mbd <- long[mbd_group == TRUE, uniqueN(id)]
n_bh  <- long[base_hba1c_diab == TRUE, uniqueN(id)]
n_med <- long[on_med == TRUE, uniqueN(paste(id, visit))]

# Methods log: "Not known" medication is treated as not on medication.
unk <- long[med_unknown == TRUE, .(people = uniqueN(id),
             with_lab_values = uniqueN(id[!is.na(value)])), by = visit]
fwrite(unk, file.path(cfg$paths$outputs, "logs", "medication_not_known.csv"))
n_ltfu_2h24 <- long[visit == 24 & test == "ohpg" & lost_to_followup == TRUE, .N]

saveRDS(long, file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
fwrite(long, file.path(cfg$paths$outputs, "data", "kdpp_long.csv"))
saveRDS(kdpp_baseline(w), file.path(cfg$paths$outputs, "data", "kdpp_baseline.rds"))

record_numbers(cfg,
  n_enrolled = nrow(w), n_clusters = uniqueN(w$cluster0),
  n_control = sum(w$arms0 == "Control"), n_intervention = sum(w$arms0 == "Intervention"),
  staging_mismatch_hba1c = sum(mm_h$mismatch), staging_mismatch_fpg_ogtt = sum(mm_g$mismatch),
  n_complete_hba1c = complete[test == "hba1c", N], n_complete_fpg = complete[test == "fpg", N],
  n_complete_ohpg = complete[test == "ohpg", N],
  n_base_pre_hba1c = base_pre[["hba1c"]], n_base_pre_fpg = base_pre[["fpg"]],
  n_base_pre_ohpg = base_pre[["ohpg"]], n_base_pre_all3 = base_pre[["all3"]],
  n_missing_by_design = n_mbd, n_base_hba1c_diabetes = n_bh,
  n_visits_on_medication = n_med, n_24m_ohpg_lost_to_followup = n_ltfu_2h24,
  n_med_unknown_12m = unk[visit == 12, people], n_med_unknown_24m = unk[visit == 24, people])

cat("\n== CHECKPOINT 1 ==\n")
cat("HbA1c vs hba1cada mismatches by visit:\n"); print(mm_h)
cat("FPG/2hPG vs glycemiaADA mismatches by visit:\n"); print(mm_g)
cat("People with all three visits (staged):\n"); print(complete)
cat("Baseline prediabetes:\n"); print(base_pre)
cat("Missing-by-design group (12m diabetes by FPG/2hPG):", n_mbd, "\n")
cat("Baseline HbA1c >= 6.5:", n_bh, "(expected", cfg$trial$n_baseline_hba1c_diabetes, ")\n")
cat("Person-visits on diabetes medication (staged diabetes):", n_med, "\n")
cat("24m 2hPG lost to follow-up (not by design):", n_ltfu_2h24, "\n")
cat("Medication 'Not known' (treated as not on medication):\n"); print(unk)
