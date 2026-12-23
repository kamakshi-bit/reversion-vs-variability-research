# CHARLS step 2-3: link, analysis files, attrition, fasting-code check,
# implausible values, FPG and HbA1c descriptives. HbA1c is descriptives only.
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "20_charls_load")
tdir <- file.path(c2$outputs, "tables"); ddir <- file.path(c2$outputs, "data")
for (x in c(tdir, ddir, file.path(c2$outputs, "figures"))) dir.create(x, recursive = TRUE, showWarnings = FALSE)

d <- charls_read(cfg)
charls_check_mgdl(d$glu11); charls_check_mgdl(d$glu15)

# ---- ID link check (analysis links through Harmonized ID_w1 -> ID)
link <- data.table(n_wave1 = nrow(d), rule_agrees = sum(charls_id_w3(d$ID_w1) == d$ID),
                   n_blood11 = sum(d$blood11), n_blood11_and_15 = sum(d$blood11 & d$blood15))
link[, pct_agree := 100 * rule_agrees / n_wave1]
fwrite(link, file.path(tdir, "id_link.csv"))

# ---- fasting-code check: glucose must be higher in the non-fasting group at both waves
fq <- function(x) list(n = sum(!is.na(x)), median = median(x, na.rm = TRUE),
                       q25 = quantile(x, .25, na.rm = TRUE), q75 = quantile(x, .75, na.rm = TRUE))
fcheck <- rbind(d[blood11 == TRUE, c(list(wave = v[1]), fq(glu11)), by = .(group = fifelse(fast11_code %in% 1, "code 1", "not 1"))],
                d[blood15 == TRUE & !is.na(fast15_code), c(list(wave = v[2]), fq(glu15)), by = .(group = paste("code", fast15_code))])
fwrite(fcheck, file.path(tdir, "fasting_code_check.csv"))
ok <- fcheck[wave == v[1] & group == "not 1", median] > fcheck[wave == v[1] & group == "code 1", median] &
      fcheck[wave == v[2] & group == "code 2", median] > fcheck[wave == v[2] & group == "code 1", median]
if (!ok) stop("Fasting-code check failed: glucose not higher in the non-fasting group at both waves")

# ---- implausible values (fasting glucose, among valid fasting values)
impl <- rbind(d[fast11_code %in% 1, .(wave = v[1], n_fasting = sum(!is.na(glu11)), lt40 = sum(glu11 < c2$fpg_min, na.rm = TRUE),
                                      lt54 = sum(glu11 < c2$fpg_min_sens, na.rm = TRUE), gt500 = sum(glu11 > 500, na.rm = TRUE))],
              d[fast15_code %in% 1, .(wave = v[2], n_fasting = sum(!is.na(glu15)), lt40 = sum(glu15 < c2$fpg_min, na.rm = TRUE),
                                      lt54 = sum(glu15 < c2$fpg_min_sens, na.rm = TRUE), gt500 = sum(glu15 > 500, na.rm = TRUE))])
# counts 1-4 are suppressed in the tracked table (small-cell rule); exact values stay in numbers.json (not tracked)
fwrite(impl[, lapply(.SD, function(x) if (is.numeric(x) && !identical(x, impl$wave)) fifelse(x > 0 & x < 5, "<5", as.character(x)) else x)],
       file.path(tdir, "implausible_fpg.csv"))

att <- charls_attrition(d, cfg)
fwrite(att$steps, file.path(tdir, "attrition.csv")); fwrite(att$status_2015, file.path(tdir, "attrition_status_2015.csv"))

# ---- long tables
fpg <- charls_long(d, cfg, "fpg"); a1c <- charls_long(d, cfg, "hba1c")
saveRDS(list(d = d, fpg = fpg, hba1c = a1c), file.path(ddir, "charls.rds"))   # individual-level: never committed

# ---- distributions
dist <- function(x) { x <- x[!is.na(x)]
  c(list(n = length(x), mean = mean(x), sd = sd(x)), as.list(setNames(quantile(x, 1:9 / 10), paste0("p", 1:9 * 10)))) }
both <- function(l) l[, if (all(!is.na(value))) .SD, by = id]
desc <- function(l, tn, filt) rbind(
  l[, c(list(test = tn, sample = "all eligible", filter = filt), dist(value)), by = visit],
  both(l)[, c(list(test = tn, sample = "both waves", filter = filt), dist(value)), by = visit])
# FPG
fdesc <- desc(fpg, "fpg", "fasting, >= 40")
# HbA1c (descriptives only): both waves, all / no history at either wave, with and without < 4.0 at either wave
a1 <- a1c[, both := all(!is.na(value)), by = id][both == TRUE]
a1[, `:=`(hist_any = any(on_med), low = any(value < c2$hba1c_low)), by = id]
sets <- list("both waves, all" = a1, "both waves, no diabetes history" = a1[hist_any == FALSE],
             "both waves, all, HbA1c >= 4.0" = a1[low == FALSE],
             "both waves, no diabetes history, HbA1c >= 4.0" = a1[hist_any == FALSE & low == FALSE])
hdesc <- rbindlist(lapply(names(sets), function(s) sets[[s]][, c(list(test = "hba1c", sample = s, filter = ""), dist(value)), by = visit]))
dist_all <- rbind(fdesc, hdesc)[, label := fifelse(test == "hba1c", c2$hba1c_label, "")]
fwrite(dist_all, file.path(tdir, "distributions.csv"))

# ---- shift (people with both waves) and before/after stage counts on values only
shift <- function(l) { w <- dcast(both(l), id ~ visit, value.var = "value"); x <- w[[as.character(v[2])]] - w[[as.character(v[1])]]
  list(n = length(x), mean_shift = mean(x), sd_shift = sd(x), median_shift = median(x)) }
xtab_vals <- function(l, tst) { st <- cfg$staging[[tst]]; l <- copy(both(l)); l[, s := stage_value(value, st)]
  w <- dcast(l, id ~ visit, value.var = "s"); setnames(w, as.character(v), c("from", "to"))
  w[, .N, by = .(from, to)][, row_n := sum(N), by = from][, pct := 100 * N / row_n][order(from, to)] }
shifts <- rbind(data.table(test = "fpg", sample = "both waves, fasting, >= 40", as.data.table(shift(fpg))),
                rbindlist(lapply(names(sets), function(s) data.table(test = "hba1c", sample = s, as.data.table(shift(sets[[s]]))))))
fwrite(shifts, file.path(tdir, "shift.csv"))
xt <- rbind(xtab_vals(fpg, "fpg")[, `:=`(test = "fpg", sample = "both waves, values only")],
            rbindlist(lapply(names(sets), function(s) xtab_vals(sets[[s]], "hba1c")[, `:=`(test = "hba1c", sample = s)])))
xt[test == "hba1c", label := c2$hba1c_label]
fwrite(xt, file.path(tdir, "stage_crosstab_values_only.csv"))

record_charls(cfg, id_rule_agree_pct = link$pct_agree, n_blood11_and_15 = link$n_blood11_and_15,
              fasting_check_passed = ok,
              fpg_shift_mgdl = round(shifts[test == "fpg", mean_shift], 2),
              hba1c_shift_pct_points = round(shifts[sample == "both waves, all", mean_shift], 3),
              n_excluded_fpg_lt40_2011 = impl[wave == v[1], lt40], n_excluded_fpg_lt40_2015 = impl[wave == v[2], lt40],
              n_eligible_fpg = uniqueN(fpg$id), n_eligible_hba1c = uniqueN(a1c$id))
cat("\n== CHARLS load ==\n"); print(link); print(fcheck); print(impl); print(att$steps); print(att$status_2015)
print(dist_all[, .(test, sample, visit, n, mean = round(mean, 2), sd = round(sd, 2), p10, p50 = p50, p90)])
print(shifts, digits = 3); print(xt, digits = 3)
