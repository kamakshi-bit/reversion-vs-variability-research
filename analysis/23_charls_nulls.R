# CHARLS step 5: Null C and C-LT for FPG (log scale), wave fixed effect for drift,
# random intercept per person nested in community, within-person SD fixed per wave
# at published values. n_sims simulated cohorts per null; excess with combined
# community-bootstrap + simulation 95% intervals; Holm within each null across the
# 2 FPG primary cells; validation.
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "23_charls_nulls")
set.seed(cfg$seed)
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
tdir <- file.path(c2$outputs, "tables"); ddir <- file.path(c2$outputs, "data")

fd <- to_model_scale(fpg[on_med == FALSE], "fpg")
base <- charls_base_params(fd, "fpg")
target <- charls_target(fd, "fpg", v)
base_var <- fd[visit == v[1] & !is.na(value), var(value)]
design <- charls_design(fpg, cfg)
y11 <- fd[visit == v[1] & !is.na(value), value]
mk <- function(p, mix) { if (mix) p <- charls_add_mixture(p, y11, if (is.null(p$sd_e_visit)) p$sd_e[["fpg"]] else p$sd_e_visit[1, 1])
  p <- calibrate_mu(p, design, cfg$staging, target, cfg$calib_reps, cfg$calib_iters); p$target <- target; p }
pub <- lapply(c2$nulls, function(nl) charls_null_params(base, c2$cvi_fpg, nl$cva, base_var))
pA <- base; pA$phi[] <- 0
# primary: mixture between-person level (pre-specified); superseded: normal (misfit), supplementary
params <- c(lapply(pub, mk, mix = TRUE), list(charls_A_diag = mk(pA, TRUE)),
            setNames(lapply(pub, mk, mix = FALSE), paste0(names(pub), "_normal")), list(charls_A_diag_normal = mk(pA, FALSE)))
mixtab <- rbindlist(lapply(names(params), function(nm) { mc <- params[[nm]]$mix_check; if (is.null(mc)) return(NULL)
  rbindlist(lapply(mc, function(m) data.table(null = nm, k = m$k, component = seq_len(m$k), pi = m$pi, mean_log = m$mean,
    sd_level = m$sd, sd_obs = m$sd_obs, loglik = m$loglik, bic = m$bic))) }))
fwrite(mixtab, file.path(tdir, "mixture_parameters.csv"))
ptab <- rbindlist(lapply(names(params), function(nm) { p <- params[[nm]]
  data.table(null = nm, total_cv_2011 = p$total_cv_visit[[1]] %||% NA, total_cv_2015 = p$total_cv_visit[[2]] %||% NA,
             sd_within_2011 = if (is.null(p$sd_e_visit)) p$sd_e[["fpg"]] else p$sd_e_visit[1, 1],
             sd_within_2015 = if (is.null(p$sd_e_visit)) p$sd_e[["fpg"]] else p$sd_e_visit[1, 2], mixture = !is.null(p$level_mix),
             sd_within_nullA = base$sd_e[["fpg"]], sd_cluster = p$sd_c[["fpg"]], sd_between = p$sd_p[["fpg"]],
             baseline_var = base_var, calib_gap_2011 = p$calib_gap[1, 1], calib_gap_2015 = p$calib_gap[1, 2]) }))
fwrite(ptab, file.path(tdir, "null_parameters.csv"))
saveRDS(list(params = params, base = base, target = target, base_var = base_var), file.path(ddir, "null_params.rds"))

summ <- function(l) list(tm = transition_matrices(l, v), cp = cumulative_progression(l, v),
  dec = l[visit == v[1] & !is.na(value), .(decile = paste0("p", 1:9 * 10), value = quantile(log(value), 1:9 / 10))])
RNGkind("L'Ecuyer-CMRG")   # each simulation still sets its own seed
res <- lapply(seq_along(params), function(k) {
  out <- parallel::mclapply(seq_len(c2$n_sims), mc.cores = cfg$n_cores, function(i) {
    set.seed(cfg$seed + 10000 * k + i)
    s <- summ(simulate_trial(params[[k]], design, cfg$staging)$long)
    lapply(s, function(x) x[, sim := i]) })
  lapply(list(tm = "tm", cp = "cp", dec = "dec"), function(x) rbindlist(lapply(out, `[[`, x))[, null := names(params)[k]]) })
sims <- list(tm = rbindlist(lapply(res, `[[`, "tm")), cp = rbindlist(lapply(res, `[[`, "cp")), dec = rbindlist(lapply(res, `[[`, "dec")))
saveRDS(sims, file.path(ddir, "sim_summaries.rds"))

obs <- transition_matrices(fpg, v)
tmf <- function(d) transition_matrices(d, v)
set.seed(cfg$seed)
boot <- cluster_bootstrap(fpg, c2$n_boot, tmf)
saveRDS(boot, file.path(ddir, "boot_observed_tm.rds"))
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
ex <- rbindlist(lapply(names(params), function(nl) {
  set.seed(cfg$seed)
  r <- analyse_excess(obs, boot, sims$tm[null == nl], c("overall", "overall"))
  merge(r$ex, charls_excess_p(r$pairs), by = KEYS)[, null := nl] }))
ex[, status := fcase(grepl("_normal$", null), "superseded: normal between-person distribution, misfit",
                     grepl("_A_diag", null), "diagnostic (fitted within-person SD)", default = "primary CHARLS null")]
ex[, primary := paste(from, to) %in% prim[, paste(from, to)]]
ex[primary == TRUE, p_holm := p.adjust(p, "holm"), by = null]
fwrite(ex, file.path(tdir, "excess_all_cells.csv"))
out <- ex[primary == TRUE, .(null, status, transition = paste(from, "->", to), at_risk = obs_row_n, obs_n, obs_pct, exp_pct,
                             excess, excess_lo, excess_hi, vs_noise, p, p_holm)]
fwrite(out[!grepl("_normal$", null)], file.path(tdir, "primary_outcomes.csv"))
fwrite(out[grepl("_normal$", null)], file.path(tdir, "primary_outcomes_superseded_normal.csv"))

# ---- acceptance rule (pre-specified): observed 2011 deciles and at-risk count inside 95% sim intervals
# observed rounded as simulated values are (cfg$staging digits) so rounding cannot fail the check
od <- data.table(decile = paste0("p", 1:9 * 10), observed = quantile(log(round(exp(y11), cfg$staging$fpg$digits)), 1:9 / 10))
oar <- obs[from == "prediabetes" & to == "normal", row_n]
acc <- rbindlist(lapply(names(params), function(nl) charls_acceptance(sims$dec[null == nl], od,
  sims$tm[null == nl & from == "prediabetes" & to == "normal", row_n], oar)[, null := nl]))
fwrite(acc, file.path(tdir, "acceptance_rule.csv"))
accs <- acc[, .(n_checks = .N, n_outside = sum(!inside), accepted = all(inside)), by = null]
fwrite(accs, file.path(tdir, "acceptance_summary.csv"))

# ---- validation (not used for calibration)
ocp <- cumulative_progression(fpg, v)
vcp <- sims$cp[, .(sim_mean = mean(pct), sim_lo = quantile(pct, .025), sim_hi = quantile(pct, .975)), by = null][, `:=`(stat = "pct diabetic by 2015 among non-diabetic at 2011", observed = ocp$pct)]
ar <- function(x) x[to == "normal" & from != "diabetes", .(from, row_n)]
var_ <- merge(sims$tm[to == "normal" & from != "diabetes", .(sim_mean = mean(row_n), sim_lo = quantile(row_n, .025), sim_hi = quantile(row_n, .975)), by = .(null, from)],
              ar(obs)[, .(from, observed = row_n)], by = "from")[, stat := paste("at risk 2011:", from)][, from := NULL]
val <- rbind(vcp, var_, use.names = TRUE)
val[, fit := fcase(observed < sim_lo, "null overpredicts", observed > sim_hi, "null underpredicts", default = "ok")]
fwrite(val, file.path(tdir, "null_validation.csv"))

g <- function(nl, t) out[null == nl & transition == t]
record_charls(cfg, acceptance = setNames(lapply(accs$accepted, identity), accs$null),
  mixture = lapply(split(mixtab[k == 2], by = "null"), function(r) list(pi = round(r$pi, 4), mean_log = round(r$mean_log, 4), sd_level = round(r$sd_level, 4))))
for (nl in names(params)) for (t in out[null == nl, transition]) {
  r <- g(nl, t); key <- paste0("excess_", nl, "_", sub(".* -> ", "", t))
  do.call(record_charls, c(list(cfg), setNames(list(list(obs = round(r$obs_pct, 2), exp = round(r$exp_pct, 2),
    excess = round(r$excess, 2), lo = round(r$excess_lo, 2), hi = round(r$excess_hi, 2), class = r$vs_noise,
    p_holm = signif(r$p_holm, 3))), key)))
}
cat("\n== CHARLS Null C / C-LT ==\n"); print(ptab, digits = 4); print(mixtab, digits = 4); print(accs); print(acc[inside == FALSE]); print(out, digits = 3); print(val, digits = 3)
