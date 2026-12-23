# Diagnostics only (not part of run_all.R, changes no analysis): why does FPG
# reversion stay above even at the two-wave Null A within-person SD?
# Writes outputs/charls/tables/diag_*.csv. Run after analysis/23_charls_nulls.R.
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits); vc <- as.character(v)
out <- function(x, n) fwrite(x, file.path(c2$outputs, "tables", paste0("diag_", n, ".csv")))
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
np <- readRDS(file.path(c2$outputs, "data", "null_params.rds"))
boot <- readRDS(file.path(c2$outputs, "data", "boot_observed_tm.rds"))
sims_prev <- readRDS(file.path(c2$outputs, "data", "sim_summaries.rds"))
design <- charls_design(fpg, cfg)
tmf <- function(d) transition_matrices(d, v)
obs <- tmf(fpg)
set.seed(cfg$seed)

# ---- two-wave Null A (fitted within-person SD, same structure otherwise)
pA <- np$base; pA$phi[] <- 0
pA <- calibrate_mu(pA, design, cfg$staging, np$target, cfg$calib_reps, cfg$calib_iters)
RNGkind("L'Ecuyer-CMRG")
simA <- parallel::mclapply(seq_len(c2$n_sims), mc.cores = cfg$n_cores, function(i) {
  set.seed(cfg$seed + 90000 + i); simulate_trial(pA, design, cfg$staging)$long[, sim := i] })
tmA <- rbindlist(lapply(simA, tmf), idcol = "sim")
allsim <- rbind(sims_prev$tm, tmA[, null := "charls_A"], fill = TRUE)
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
tab <- rbindlist(lapply(unique(allsim$null), function(nl) {
  set.seed(cfg$seed); r <- analyse_excess(obs, boot, allsim[null == nl], c("overall", "overall"))
  merge(r$ex, charls_excess_p(r$pairs), by = KEYS)[paste(from, to) %in% prim[, paste(from, to)]][, null := nl] }))
tab[, p_holm := p.adjust(p, "holm"), by = null]
out(tab[, .(null, transition = paste(from, "->", to), at_risk = obs_row_n, obs_pct, exp_pct, exp_row_n, excess, excess_lo, excess_hi, vs_noise, p_holm)], "primary_with_nullA")
out(data.table(sd_within_nullA = pA$sd_e[["fpg"]], sd_person = pA$sd_p[["fpg"]], sd_cluster = pA$sd_c[["fpg"]]), "nullA_params")

# ---- simulated long tables for C (first 200, same seeds as the primary run) and A
k <- which(names(np$params) == "charls_C")
simC <- parallel::mclapply(1:200, mc.cores = cfg$n_cores, function(i) {
  set.seed(cfg$seed + 10000 * k + i); simulate_trial(np$params[[k]], design, cfg$staging)$long[, sim := i] })
S <- rbind(rbindlist(simC)[, src := "Null C"], rbindlist(simA[1:200])[, src := "Null A"])
O <- copy(fpg[hist11 == FALSE])[, `:=`(sim = 0L, src = "observed")]
cols <- c("id", "visit", "value", "stage", "sim", "src")
X <- rbind(O[, ..cols], S[, ..cols])
X[, lv := log(value)]
bs <- X[visit == v[1], .(id, sim, src, base_stage = stage, base_lv = lv)]
X <- merge(X, bs, by = c("id", "sim", "src"))

skew <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / sd(x)^3 }
kurt <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^4) / var(x)^2 }
# (a) SD by wave; (d) shape by wave
a <- X[!is.na(lv), .(n = .N / uniqueN(sim), sd = sd(lv), skew = skew(lv), kurtosis = kurt(lv)), by = .(src, visit)]
W <- dcast(X, src + sim + id + base_stage + base_lv ~ visit, value.var = "lv")
setnames(W, vc, c("y1", "y2")); W[, dlt := y2 - y1]
d <- W[!is.na(dlt), .(n = .N / uniqueN(sim), visit = "change 2015-2011", sd = sd(dlt), skew = skew(dlt), kurtosis = kurt(dlt)), by = src]
out(rbind(a, d, fill = TRUE)[order(src, visit)], "shape_by_wave")
# (b) deciles by wave, overall and by baseline stage
dq <- function(x) as.list(setNames(quantile(x, 1:9 / 10, na.rm = TRUE), paste0("p", 1:9 * 10)))
b <- rbind(X[!is.na(lv), c(list(group = "all"), dq(lv)), by = .(src, visit)],
           X[!is.na(lv) & base_stage %in% c("normal", "prediabetes"), c(dq(lv)), by = .(src, visit, group = base_stage)], fill = TRUE)
out(b[order(group, visit, src)], "deciles_log")
# (c) mean change by decile of 2011 FPG (deciles from observed 2011 values)
cuts <- quantile(W[src == "observed", base_lv], 0:10 / 10, na.rm = TRUE); cuts[c(1, 11)] <- c(-Inf, Inf)
W[, dec := cut(base_lv, cuts, labels = 1:10)]
cc <- W[!is.na(dlt), .(n = .N / uniqueN(sim), mean_change_log = mean(dlt), mean_2011_mgdl = exp(mean(base_lv))), by = .(src, dec)]
out(dcast(cc, dec ~ src, value.var = c("mean_change_log", "n")), "change_by_decile")

# (e) reversion without 2011 values < 54, and without PSUs with unusual 2011 distributions
psu <- fpg[visit == v[1] & !hist11 & !is.na(value), .(n = .N, med = median(log(value)), sd = sd(log(value))), by = cluster]
psu[, `:=`(z_med = (med - median(med)) / mad(med), z_sd = (sd - median(sd, na.rm = TRUE)) / mad(sd, na.rm = TRUE))]
odd <- psu[n >= 5 & (abs(z_med) > 3 | abs(z_sd) > 3), cluster]
expC <- allsim[null == "charls_C" & from == "prediabetes" & to == "normal", mean(pct)]
expA <- allsim[null == "charls_A" & from == "prediabetes" & to == "normal", mean(pct)]
rev <- function(dd, nm) { t <- tmf(dd)[from == "prediabetes" & to == "normal"]
  data.table(subset = nm, at_risk = t$row_n, obs_pct = t$pct, exp_C = expC, exp_A = expA) }
low_ids <- fpg[visit == v[1] & value < c2$fpg_min_sens, id]
e <- rbind(rev(fpg, "primary"), rev(fpg[!id %in% low_ids], "without 2011 FPG < 54"),
           rev(fpg[!cluster %in% odd], sprintf("without %d PSUs with |z| > 3 (2011 median or SD)", length(odd))),
           rev(fpg[!id %in% low_ids & !cluster %in% odd], "without both"))
out(e, "reversion_subsets"); out(psu[cluster %in% odd], "odd_psus")
# 2015 value grid (reported mmol/L to 0.1?)
g15 <- fpg[visit == v[2] & !is.na(value), .(n = .N, on_0.1_mmol_grid = mean(abs(value / 18.018 - round(value / 18.018, 1)) < 0.002))]
out(g15, "grid_2015")
cat("done\n")
