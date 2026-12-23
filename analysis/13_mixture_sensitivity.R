# K-DPP mixture sensitivity for FPG and 2hPG (rule in decisions.md, logged before
# running). In the screening population the between-person level of log FPG and
# log 2hPG is a two-component normal mixture (Gaussian copula: each person keeps
# the normal score of the current model, so cross-test and cluster dependence are
# unchanged). Mixture parameters and baseline drift are calibrated to enrolled
# BASELINE deciles under the OGTT exclusion share; no follow-up quantity is used.
# Everything else is as in the primary nulls. Writes outputs/tables/mixture_*.csv
# only; existing outputs are not touched.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "13_mixture_sensitivity")
mx <- cfg$mixture_kdpp
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
np <- readRDS(file.path(cfg$paths$outputs, "data", "null_params.rds"))$params
boot <- readRDS(file.path(cfg$paths$outputs, "data", "boot_observed_tm.rds"))
design <- kdpp_design(long, cfg); visits <- unlist(cfg$visits); arms <- unlist(cfg$arms)
tdir <- file.path(cfg$paths$outputs, "tables"); glu <- unlist(mx$tests)
tr <- cfg$trial; target_excl <- tr$n_excluded_diabetes / tr$n_ogtt
dq <- function(x) quantile(x, 1:9 / 10, na.rm = TRUE)
obs_dec <- sapply(glu, function(t) dq(log(round(long[visit == visits[1] & test == t, value], cfg$staging[[t]]$digits))))

# theta per test: logit weight, gap between component means, log SD 1, log SD 2, baseline drift
th2mix <- function(th) list(k = 2, pi = c(plogis(th[1]), 1 - plogis(th[1])), mean = c(0, th[2]), sd = exp(th[3:4]))
set_theta <- function(p, theta) { for (j in seq_along(glu)) { th <- theta[(j - 1) * 5 + 1:5]
  p$level_mix[[glu[j]]] <- th2mix(th); p$mu[glu[j], 1] <- th[5] }; p }
base_stats <- function(p, n, seed) { set.seed(seed)
  s <- lapply(seq_len(n), function(i) simulate_trial(p, design, cfg$staging))
  b <- rbindlist(lapply(s, function(x) x$long[visit == visits[1] & test %in% glu]))
  list(dec = sapply(glu, function(t) dq(log(b[test == t, value]))),
       excl = sum(sapply(s, function(x) x$screen[["excluded"]])) / sum(sapply(s, function(x) x$screen[["passed"]]))) }
objective <- function(theta, nullp) {   # infeasible points (a cluster runs out of eligible people) get a large value
  r <- tryCatch(base_stats(set_theta(nullp, theta), mx$obj_reps, mx$obj_seed), error = function(e) NULL)
  if (is.null(r)) return(1e6)
  sum((r$dec - obs_dec)^2) + mx$excl_penalty * (r$excl - target_excl)^2 }
start <- function(p) unlist(lapply(glu, function(t) { j <- match(t, p$tests)
  s <- sqrt(p$sd_c[[j]]^2 + (p$sd_p[[j]] * p$sd_scale[[j]])^2)
  c(qlogis(0.7), 0.5 * s, log(0.8 * s), log(1.2 * s), p$mu[t, 1]) }))
fit_mixture <- function(p, init = start(p)) {
  o <- optim(init, objective, nullp = p, method = "Nelder-Mead", control = list(maxit = mx$maxit, reltol = 1e-10))
  p <- set_theta(p, o$par); p$theta <- o$par; p$opt <- list(value = o$value, convergence = o$convergence, counts = o$counts[[1]])
  p <- calibrate_mu(p, design, cfg$staging, p$target, cfg$calib_reps, cfg$calib_iters)
  p
}

# ---- calibrate A, B, C; C-LT L1/L2 reuse C's glucose parameters (only HbA1c CVA differs)
base_nulls <- c("primary_A", "primary_B", cfg$null_c$name)
RNGkind("L'Ecuyer-CMRG")
fits <- parallel::mclapply(base_nulls, mc.cores = min(3, cfg$n_cores), function(nl) fit_mixture(np[[nl]]))
pm <- setNames(fits, paste0(base_nulls, "_mix"))
for (nm in names(cfg$null_c_lt)) { q <- np[[nm]]; q$level_mix <- pm[[paste0(cfg$null_c$name, "_mix")]]$level_mix
  q$mu[glu, 1] <- pm[[paste0(cfg$null_c$name, "_mix")]]$mu[glu, 1]
  pm[[paste0(nm, "_mix")]] <- calibrate_mu(q, design, cfg$staging, q$target, cfg$calib_reps, cfg$calib_iters) }
partab <- rbindlist(lapply(names(pm), function(nm) rbindlist(lapply(glu, function(t) { m <- pm[[nm]]$level_mix[[t]]
  data.table(null = nm, test = t, component = 1:2, pi = m$pi, mean_offset_log = m$mean, sd_level_log = m$sd,
             baseline_drift_log = pm[[nm]]$mu[t, 1], objective = pm[[nm]]$opt$value %||% NA,
             nm_convergence = pm[[nm]]$opt$convergence %||% NA, nm_evaluations = pm[[nm]]$opt$counts %||% NA) }))))
fwrite(partab, file.path(tdir, "mixture_parameters.csv"))
saveRDS(pm, file.path(cfg$paths$outputs, "data", "mixture_params.rds"))

# ---- n_sims simulated trials per mixture null
summ <- function(s) { l <- s$long
  list(tm = transition_matrices(with_overall(l), visits), rr = reverter_risk(with_overall(l), visits),
       mbd = data.table(n_12m_glucose_diagnosis = uniqueN(l[mbd_group == TRUE, id])),
       base = rbind(l[visit == visits[1] & test %in% glu, .(stat = paste0(test, "_p", 1:9 * 10), value = dq(log(value))), by = test][, test := NULL],
                    data.table(stat = c("excluded_share", "idrs_pass_share"),
                               value = c(s$screen[["excluded"]] / s$screen[["passed"]], s$screen[["passed"]] / s$screen[["screened"]])))) }
parts <- c("tm", "rr", "mbd", "base")
res <- lapply(seq_along(pm), function(k) {
  out <- parallel::mclapply(seq_len(cfg$n_sims), mc.cores = cfg$n_cores, function(i) {
    set.seed(cfg$seed + 10000 * (k + 20) + i)
    lapply(summ(simulate_trial(pm[[k]], design, cfg$staging)), function(x) x[, sim := i]) })
  lapply(setNames(parts, parts), function(x) rbindlist(lapply(out, `[[`, x))[, null := names(pm)[k]]) })
sims <- lapply(setNames(parts, parts), function(x) rbindlist(lapply(res, `[[`, x)))
saveRDS(sims, file.path(cfg$paths$outputs, "data", "mixture_sim_summaries.rds"))

# ---- acceptance (baseline deciles + exclusion share) and validation (12m diagnoses, at-risk)
obs_base <- rbind(data.table(stat = paste0(rep(glu, each = 9), "_p", 1:9 * 10), observed = as.vector(obs_dec)),
                  data.table(stat = c("excluded_share", "idrs_pass_share"), observed = c(target_excl, tr$idrs_pass_rate)))
acc <- merge(sims$base[, .(sim_lo = quantile(value, .025), sim_hi = quantile(value, .975), sim_median = median(value)), by = .(null, stat)],
             obs_base, by = "stat")
acc[, inside := observed >= sim_lo - 1e-9 & observed <= sim_hi + 1e-9]
acc[, role := fifelse(stat == "idrs_pass_share", "check (met by construction)", "acceptance")]
acc[, test := sub("_p[0-9]+$", "", stat)]
fwrite(acc, file.path(tdir, "mixture_acceptance.csv"))
accs <- acc[role == "acceptance", .(n_checks = .N, n_outside = sum(!inside),
                                    excl_inside = all(inside[stat == "excluded_share"])), by = .(null, test = fifelse(test == "excluded_share", "all", test))]
acc_test <- rbindlist(lapply(glu, function(t) acc[role == "acceptance" & (test == t | stat == "excluded_share"),
  .(test = t, n_checks = .N, n_outside = sum(!inside), accepted = all(inside)), by = null]))
fwrite(acc_test, file.path(tdir, "mixture_acceptance_summary.csv"))
i2 <- paste0(visits[2], "->", visits[3])
obs_tm <- transition_matrices(with_overall(long), visits)
val <- rbind(
  sims$mbd[, .(stat = "n_12m_glucose_diagnosis", test = "fpg|ohpg", sim_mean = mean(n_12m_glucose_diagnosis), sim_lo = quantile(n_12m_glucose_diagnosis, .025),
               sim_hi = quantile(n_12m_glucose_diagnosis, .975)), by = null][, observed := long[, uniqueN(id[mbd_group])]],
  merge(sims$tm[arm == "overall" & interval == i2 & from == "prediabetes" & to == "normal",
                .(sim_mean = mean(row_n), sim_lo = quantile(row_n, .025), sim_hi = quantile(row_n, .975)), by = .(null, test)],
        obs_tm[arm == "overall" & interval == i2 & from == "prediabetes" & to == "normal", .(test, observed = row_n)], by = "test")[
    , stat := paste0("at_risk_prediabetes_", i2)], use.names = TRUE)
val[, fit := fcase(observed < sim_lo, "null overpredicts", observed > sim_hi, "null underpredicts", default = "ok")]
fwrite(val, file.path(tdir, "mixture_validation.csv"))

# ---- excess: FPG primary cells (Holm across the 8 primary cells, HbA1c from the primary analysis) and 2hPG exploratory
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
norm_pt <- fread(file.path(tdir, "primary_outcomes.csv"))
norm_ex <- fread(file.path(tdir, "excess_all_cells.csv"))
ex <- rbindlist(lapply(names(pm), function(nl) {
  set.seed(cfg$seed); r <- analyse_excess(obs_tm, boot, sims$tm[null == nl], arms)
  merge(r$ex[arm == "overall"], r$arm[, .(test, interval, from, to, diff, diff_lo, diff_hi, p)],
        by = c("test", "interval", "from", "to"))[, null := nl] }))
ex[, base_null := sub("_mix$", "", null)]
fp <- ex[test == "fpg" & paste(from, to) %in% prim[, paste(from, to)]]
hb <- norm_pt[test == "hba1c", .(base_null = null, test, interval, transition, p)]
fp[, transition := paste(from, "->", to)]
hp <- rbind(fp[, .(base_null, test, interval, transition, p)], hb[base_null %in% fp$base_null])
hp[, p_holm := p.adjust(p, "holm"), by = base_null]
fp <- merge(fp, hp[test == "fpg", .(base_null, interval, transition, p_holm)], by = c("base_null", "interval", "transition"))
side <- function(x, tests, cells) {
  n <- norm_ex[arm == "overall" & test %in% tests, .(base_null = null, test, interval, from, to, normal_exp = exp_pct,
       normal_excess = excess, normal_lo = excess_lo, normal_hi = excess_hi, normal_class = vs_noise)]
  m <- merge(x[test %in% tests & cells(x)], n, by = c("base_null", "test", "interval", "from", "to"))
  m[, .(test, base_null, interval, transition = paste(from, "->", to), at_risk = obs_row_n, obs_pct,
        mix_exp = exp_pct, mix_excess = excess, mix_lo = excess_lo, mix_hi = excess_hi, mix_class = vs_noise,
        normal_exp, normal_excess, normal_lo, normal_hi, normal_class, changed = vs_noise != normal_class,
        arm_diff = diff, arm_diff_lo = diff_lo, arm_diff_hi = diff_hi, p)] }
fpg_tab <- merge(side(ex, "fpg", function(x) paste(x$from, x$to) %in% prim[, paste(from, to)]),
                 fp[, .(base_null, interval, transition, p_holm)], by = c("base_null", "interval", "transition"))
ohpg_tab <- side(ex, "ohpg", function(x) x$from == "prediabetes" & x$to != "prediabetes")
fwrite(fpg_tab, file.path(tdir, "mixture_fpg_primary.csv")); fwrite(ohpg_tab, file.path(tdir, "mixture_ohpg_exploratory.csv"))
# Supplementary table: every FPG and 2hPG cell, mixture vs normal (the mixture failed acceptance)
supp <- side(ex, c("fpg", "ohpg"), function(x) rep(TRUE, nrow(x)))
supp[, status := cfg$mixture_kdpp$supp_label]
fwrite(supp[order(test, base_null, interval, transition)], file.path(tdir, "paper", "TableS6_mixture_sensitivity.csv"))

# ---- reverters' test, FPG
rv <- fread(file.path(tdir, "reverters_later_risk.csv"))[test == "fpg" & null == "primary_A"]
q <- function(x, p) as.numeric(quantile(x[is.finite(x)], p))
sims$rr[, rd := risk_rev - risk_stay]
rs <- sims$rr[arm == "overall" & test == "fpg", .(sim_rr_median = median(rr[is.finite(rr)]), sim_rr_lo = q(rr, .025), sim_rr_hi = q(rr, .975),
                                                  sim_rd_median = median(rd, na.rm = TRUE), sim_rd_lo = q(rd, .025), sim_rd_hi = q(rd, .975)), by = null]
rs[, `:=`(rr = rv$rr, rr_lo = rv$rr_lo, rr_hi = rv$rr_hi, rd = rv$rd, rd_lo = rv$rd_lo, rd_hi = rv$rd_hi,
          events = sprintf("%d/%d vs %d/%d", as.integer(rv$d_rev), as.integer(rv$n_rev), as.integer(rv$d_stay), as.integer(rv$n_stay)))]
rs[, `:=`(rr_inside = rr >= sim_rr_lo & rr <= sim_rr_hi, rd_inside = rd >= sim_rd_lo & rd <= sim_rd_hi, low_information = TRUE)]
fwrite(rs, file.path(tdir, "mixture_reverters_fpg.csv"))

# ---- FPG tipping point (a) under the mixture Null C: raise the FPG total CV; the mixture
# (both glucose tests) is re-calibrated to baseline at every grid point, warm-started.
cname <- paste0(cfg$null_c$name, "_mix")
cells <- fpg_tab[base_null == cfg$null_c$name & mix_class == "above", .(interval, transition)]
tip <- data.table()
if (nrow(cells)) {
  base <- np[[cfg$null_c$base]]; bm <- baseline_moments(long[on_med == FALSE], base$log_tests, visits[1])
  cap <- sqrt(exp(base$sd_e[["fpg"]]^2) - 1)
  grid <- seq(np[[cfg$null_c$name]]$total_cv[["fpg"]] + cfg$tipping$step$fpg, cap + 1e-9, by = cfg$tipping$step$fpg)
  tg <- rbindlist(parallel::mclapply(seq_along(grid), mc.cores = cfg$n_cores, function(g) {
    cvs <- cfg$null_c$tests; cvs$fpg <- list(total_cv = grid[g])
    p <- null_params_published(base, cvs, bm$var, bm$mean); p$sd_scale <- np[[cfg$null_c$name]]$sd_scale; p$target <- base$target
    p <- fit_mixture(p, init = pm[[cname]]$theta)
    set.seed(cfg$seed + 70000 + g)
    s <- rbindlist(lapply(seq_len(cfg$tipping$n_sims), function(i) transition_matrices(with_overall(simulate_trial(p, design, cfg$staging)$long), visits)[, sim := i]))
    r <- analyse_excess(obs_tm, boot, s, arms)$ex[arm == "overall" & test == "fpg"]
    r[, transition := paste(from, "->", to)][cells, on = .(interval, transition)][, .(interval, transition, cv = grid[g], exp_pct, excess, excess_lo, excess_hi, vs_noise)] }))
  fwrite(tg, file.path(tdir, "mixture_tipping_fpg_grid.csv"))
  tip <- tg[vs_noise != "above"][order(cv), .SD[1], by = .(interval, transition)][, .(interval, transition, tipping_cv = cv)]
  tip <- merge(cells, tip, by = c("interval", "transition"), all.x = TRUE)
  tip[, `:=`(current_cv = np[[cfg$null_c$name]]$total_cv[["fpg"]], cap_cv = cap)]
  tip[, note := fifelse(is.na(tipping_cv), "still above at the Null A-implied CV", "")]
}
fwrite(tip, file.path(tdir, "mixture_tipping_fpg.csv"))

record_numbers(cfg, mixture_accepted = setNames(lapply(seq_len(nrow(acc_test)), function(i) acc_test$accepted[i]),
                                                paste(acc_test$null, acc_test$test, sep = "_")),
               mixture_classification_changes = fpg_tab[, sum(changed)] + ohpg_tab[, sum(changed)])
cat("\n== K-DPP MIXTURE SENSITIVITY ==\n"); print(partab, digits = 3); print(acc_test); print(acc[inside == FALSE & role == "acceptance"])
print(val, digits = 4); print(fpg_tab, digits = 3); print(ohpg_tab, digits = 3); print(rs, digits = 3); print(tip)
