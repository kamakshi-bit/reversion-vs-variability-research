# CHARLS step 4: observed FPG transitions 2011 -> 2015 with at-risk counts, and
# agreement between HbA1c and FPG stage at each wave (HbA1c labelled: frozen-sample bias).
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "22_charls_observed")
x <- readRDS(file.path(c2$outputs, "data", "charls.rds")); fpg <- x$fpg; a1c <- x$hba1c
tdir <- file.path(c2$outputs, "tables")

tm <- transition_matrices(fpg, v)
fwrite(tm, file.path(tdir, "fpg_transitions_observed.csv"))
cp <- cumulative_progression(fpg, v)
fwrite(cp, file.path(tdir, "fpg_cumulative_progression.csv"))

# agreement: both tests staged at the same wave (medication rule applied to each measured test)
both <- rbind(fpg[, .(id, visit, test = "fpg", stage)], a1c[, .(id, visit, test = "hba1c", stage)])
both[, test := factor(test, c("hba1c", "fpg"))]
xt <- dcast(both, id + visit ~ test, value.var = "stage")[!is.na(hba1c) & !is.na(fpg), .N, by = .(visit, hba1c, fpg)][order(visit, hba1c, fpg)]
kap <- kappa_table(both)
ov <- prediabetes_overlap(both)
ov[, pct_of_any_prediabetes := fifelse(combination == "none", NA_real_, 100 * n / sum(n[combination != "none"])), by = visit]
lab <- paste("exploratory; HbA1c", c2$hba1c_label)
for (t in list(xt, kap, ov)) t[, label := lab]
fwrite(xt, file.path(tdir, "agreement_crosstab.csv")); fwrite(kap, file.path(tdir, "agreement_kappa.csv"))
fwrite(ov, file.path(tdir, "agreement_prediabetes_overlap.csv"))

g <- function(f, t) tm[from == f & to == t]
record_charls(cfg,
  obs_fpg_reversion = list(n = g("prediabetes", "normal")$n, at_risk = g("prediabetes", "normal")$row_n, pct = round(g("prediabetes", "normal")$pct, 2)),
  obs_fpg_progression = list(n = g("prediabetes", "diabetes")$n, at_risk = g("prediabetes", "diabetes")$row_n, pct = round(g("prediabetes", "diabetes")$pct, 2)),
  kappa_hba1c_fpg_2011 = round(kap[visit == v[1], kappa], 3), kappa_hba1c_fpg_2015 = round(kap[visit == v[2], kappa], 3))
cat("\n== CHARLS observed ==\n"); print(tm, digits = 3); print(cp); print(xt); print(kap); print(ov, digits = 3)
