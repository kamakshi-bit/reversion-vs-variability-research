# CHARLS step 8: sensitivity analyses for the FPG primary cells under C and C-LT.
#   (w) observed transitions weighted by the 2011 blood weight (expected: primary simulations);
#   (i) inverse-probability-of-attrition weights, refit in every bootstrap replicate;
#   (e) excluding people with diabetes history at 2011 (simulated cohorts contain none);
#   (n) excluding values within +/- near_cut_fpg mg/dL of a cut-point (observed and simulated);
#   (a54) excluding fasting glucose < 54 mg/dL (observed and simulated), as K-DPP (a).
# Holm within each analysis and null across the 2 FPG primary cells.
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "26_charls_sensitivity")
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
npall <- readRDS(file.path(c2$outputs, "data", "null_params.rds"))$params
np <- npall[names(c2$nulls)]                 # mixture C and C-LT
sims <- readRDS(file.path(c2$outputs, "data", "sim_summaries.rds"))
design <- charls_design(fpg, cfg)
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
tmf <- function(d) transition_matrices(d, v)

variants <- list(
  n_near_cut = function(d) drop_near_cut(d, cfg$staging, list(fpg = c2$near_cut_fpg)),
  a54_fpg_min = function(d) drop_low_values(d, "fpg", c2$fpg_min_sens))
RNGkind("L'Ecuyer-CMRG")
sim_var <- rbindlist(lapply(match(names(np), names(npall)), function(k) rbindlist(parallel::mclapply(seq_len(c2$n_sims), mc.cores = cfg$n_cores, function(i) {
  set.seed(cfg$seed + 10000 * k + i)          # same simulated cohorts as the primary analysis
  l <- simulate_trial(npall[[k]], design, cfg$staging)$long
  rbindlist(lapply(names(variants), function(nm) tmf(variants[[nm]](l))[, variant := nm]))[, sim := i] }))[, null := names(npall)[k]]))

run <- function(name, obs_long, sim_tm, f = tmf) {
  set.seed(cfg$seed)
  obs <- f(obs_long); boot <- cluster_bootstrap(obs_long, c2$n_boot, f)
  d0 <- copy(obs_long); if ("w" %in% names(d0)) d0[, w := NULL]     # unweighted at-risk count
  un <- tmf(d0)[, .(from, to, at_risk = row_n)]
  rbindlist(lapply(names(np), function(nl) {
    r <- analyse_excess(obs, boot, sim_tm[null == nl], c("overall", "overall"))
    m <- merge(r$ex, charls_excess_p(r$pairs), by = KEYS)[paste(from, to) %in% prim[, paste(from, to)]]
    m <- merge(m, un, by = c("from", "to"))
    m[, `:=`(variant = name, null = nl, p_holm = p.adjust(p, "holm"))] }))
}
cov <- unique(fpg[, .(id, age, sex, urban)])
ipaw_tm <- function(d) {
  cv <- unique(d[, .(id)])[, oid := sub("#.*$", "", id)]
  cv <- merge(cv, cov, by.x = "oid", by.y = "id")[, oid := NULL]
  tmf(ipaw_weights(d, cv, c2$ipaw_rhs))
}
out <- rbind(
  run("w_blood_weight", copy(fpg)[, w := bloodweight], sims$tm),
  run("i_ipaw", fpg, sims$tm, ipaw_tm),
  run("e_no_history_2011", fpg[hist11 == FALSE], sims$tm),
  rbindlist(lapply(names(variants), function(nm) run(nm, variants[[nm]](fpg), sim_var[variant == nm]))), fill = TRUE)
base <- fread(file.path(c2$outputs, "tables", "primary_outcomes.csv"))[, .(null, transition, base = vs_noise)]
out[, transition := paste(from, "->", to)]
out <- merge(out, base, by = c("null", "transition"))
out[, changed := base != vs_noise]
res <- out[, .(variant, null, transition, at_risk, at_risk_weighted_sum = fifelse(variant %in% c("w_blood_weight", "i_ipaw"), obs_row_n, NA_real_), obs_pct, exp_pct, excess, excess_lo, excess_hi, vs_noise, p_holm, base, changed)]
fwrite(res, file.path(c2$outputs, "tables", "sensitivity.csv"))
record_charls(cfg, sensitivity_changed = res[, sum(changed)], sensitivity_cells = nrow(res))
cat("\n== CHARLS sensitivity ==\n"); print(res[order(variant, null, transition)], digits = 3)
