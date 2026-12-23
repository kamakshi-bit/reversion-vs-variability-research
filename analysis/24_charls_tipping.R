# CHARLS step 6: the lab change.
# Uses the mixture between-person level (decisions.md). (a) For every FPG primary cell "above" under a null, raise the biological CV
#     (common to both waves; per-wave CVA fixed) on a grid until the combined
#     interval includes 0, up to the within-person SD of the two-wave Null A.
# (b) Linear recalibration of observed 2015 FPG, y' = m + b (y - m), m = mean of
#     valid 2015 values (mean unchanged), b on a grid. Observed data, bootstrap
#     and drift calibration are redone at every b; the range of b over which each
#     cell keeps its classification is reported. No value of b is claimed true.
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "24_charls_tipping")
RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
np <- readRDS(file.path(c2$outputs, "data", "null_params.rds"))
boot <- readRDS(file.path(c2$outputs, "data", "boot_observed_tm.rds"))
ex <- fread(file.path(c2$outputs, "tables", "excess_all_cells.csv"))
tdir <- file.path(c2$outputs, "tables")
design <- charls_design(fpg, cfg)
tmf <- function(d) transition_matrices(d, v)
obs <- tmf(fpg)
main <- names(c2$nulls)                     # mixture C and C-LT (primary CHARLS nulls)
cells <- ex[primary == TRUE & null %in% main, .(null, from, to, vs_noise)]
y11 <- to_model_scale(fpg[on_med == FALSE], "fpg")[visit == v[1] & !is.na(value), value]

run_point <- function(p, obs_tm, boot_tm, target, seed) {
  set.seed(seed)
  p <- calibrate_mu(p, design, cfg$staging, target, cfg$calib_reps, cfg$calib_iters)
  sims <- rbindlist(lapply(seq_len(c2$tipping_n_sims), function(i) tmf(simulate_trial(p, design, cfg$staging)$long)[, sim := i]))
  r <- analyse_excess(obs_tm, boot_tm, sims, c("overall", "overall"))$ex
  r[paste(from, to) %in% cells[, paste(from, to)], .(from, to, exp_pct, excess, excess_lo, excess_hi, vs_noise)]
}

# ---- (a) biological-CV tipping point
cap_sd <- np$base$sd_e[["fpg"]]
ga <- rbindlist(lapply(main, function(nl) {
  cva <- c2$nulls[[nl]]$cva
  cvis <- seq(c2$cvi_fpg + c2$tipping_cvi_step, 1, by = c2$tipping_cvi_step)
  tot15 <- sqrt(cvis^2 + cva[[2]]^2)
  data.table(null = nl, cvi = cvis[sqrt(log(1 + tot15^2)) <= cap_sd + 1e-9]) }))
ra <- rbindlist(parallel::mclapply(seq_len(nrow(ga)), mc.cores = cfg$n_cores, function(g) {
  nl <- ga$null[g]; p <- charls_null_params(np$base, ga$cvi[g], c2$nulls[[nl]]$cva, np$base_var)
  p <- charls_add_mixture(p, y11, p$sd_e_visit[1, 1])    # mixture refit for this within-person SD
  run_point(p, obs, boot, np$target, cfg$seed + g)[, `:=`(null = nl, cvi = ga$cvi[g],
    total_cv_2011 = p$total_cv_visit[[1]], total_cv_2015 = p$total_cv_visit[[2]])] }))
fwrite(ra, file.path(tdir, "tipping_a_grid.csv"))
above <- cells[vs_noise == "above"]
ra <- merge(ra, above[, .(null, from, to)], by = c("null", "from", "to"))
tipa <- ra[vs_noise != "above"][order(cvi), .SD[1], by = .(null, from, to)][, .(null, from, to, tipping_cvi = cvi,
          tipping_total_cv_2011 = total_cv_2011, tipping_total_cv_2015 = total_cv_2015)]
tipa <- merge(above, tipa, by = c("null", "from", "to"), all.x = TRUE)
tipa[, `:=`(current_total_cv_2011 = sapply(null, function(n) np$params[[n]]$total_cv_visit[[1]]),
            current_total_cv_2015 = sapply(null, function(n) np$params[[n]]$total_cv_visit[[2]]),
            cap_total_cv = sqrt(exp(cap_sd^2) - 1))]
tipa[, note := fifelse(is.na(tipping_cvi), "still above at the Null A-implied within-person CV", "")]
fwrite(tipa, file.path(tdir, "tipping_a.csv"))

# ---- (b) linear recalibration of 2015 values
bs <- round(seq(c2$recal_b$from, c2$recal_b$to, by = c2$recal_b$by), 2)
m15 <- fpg[visit == v[2] & !is.na(value), mean(value)]
recal <- function(b) { d <- copy(fpg); d[visit == v[2] & !is.na(value), value := m15 + b * (value - m15)]
  d[, stage := NULL]; add_stage(d, cfg$staging) }
gb <- CJ(null = main, b = bs)
rb <- rbindlist(parallel::mclapply(seq_len(nrow(gb)), mc.cores = cfg$n_cores, function(g) {
  set.seed(cfg$seed + 50000 + g)
  d <- recal(gb$b[g]); o <- tmf(d); bt <- cluster_bootstrap(d, c2$n_boot, tmf)
  tg <- charls_target(to_model_scale(d[on_med == FALSE], "fpg"), "fpg", v)
  run_point(np$params[[gb$null[g]]], o, bt, tg, cfg$seed + 60000 + g)[, `:=`(null = gb$null[g], b = gb$b[g])] }))
fwrite(rb, file.path(tdir, "tipping_b_grid.csv"))
# range of b around 1 over which the classification at b = 1 is kept (contiguous)
keep_range <- function(x, cls) { x <- x[order(b)]; ok <- x$vs_noise == cls; i1 <- which(x$b == 1)
  if (!ok[i1]) return(list(b_min = NA_real_, b_max = NA_real_))
  lo <- i1; while (lo > 1 && ok[lo - 1]) lo <- lo - 1; hi <- i1; while (hi < nrow(x) && ok[hi + 1]) hi <- hi + 1
  list(b_min = x$b[lo], b_max = x$b[hi], all_grid = all(ok)) }
tipb <- rb[, keep_range(.SD, .SD[b == 1, vs_noise]), by = .(null, from, to)]
tipb <- merge(tipb, rb[b == 1, .(null, from, to, class_at_b1 = vs_noise)], by = c("null", "from", "to"))
fwrite(tipb, file.path(tdir, "tipping_b.csv"))
# note on primary cells whose classification changes inside the quantile-check CI for b
qc <- fread(file.path(tdir, "fpg_quantile_check.csv"))
nb <- merge(tipb, rb[, .(null, from, to, b, cls = vs_noise)], by = c("null", "from", "to"))
nb <- nb[(b < b_min | b > b_max), .(below = paste(unique(cls[b < b_min]), collapse = "/"), above = paste(unique(cls[b > b_max]), collapse = "/")),
         by = .(null, from, to, b_min, b_max)]
nb[, note := trimws(paste(
  fifelse(below != "" & b_min > qc$lo, sprintf("becomes %s if 2015 values are proportionally lower at higher concentrations (b < %.2f);", below, b_min), ""),
  fifelse(above != "" & b_max < qc$hi, sprintf("becomes %s if proportionally higher (b > %.2f);", above, b_max), "")))]
nb <- nb[note != ""][, note := paste(note, sprintf("the quantile-check CI (%.3f-%.3f) does not exclude this", qc$lo, qc$hi))]
po <- fread(file.path(tdir, "primary_outcomes.csv"))
po[, note := NULL][nb[, .(null, transition = paste(from, "->", to), note)], on = .(null, transition), note := i.note]
if (!"note" %in% names(po)) po[, note := NA_character_]
fwrite(po, file.path(tdir, "primary_outcomes.csv"))

record_charls(cfg, tipping_a = lapply(split(tipa, by = c("null", "to")), function(r) list(cvi = r$tipping_cvi,
                total_2011 = round(r$tipping_total_cv_2011, 4), total_2015 = round(r$tipping_total_cv_2015, 4))),
              tipping_b = lapply(split(tipb, by = c("null", "to")), function(r) list(b_min = r$b_min, b_max = r$b_max)))
cat("\n== CHARLS tipping (a) ==\n"); print(tipa, digits = 3)
cat("\n== CHARLS tipping (b) ==\n"); print(tipb); print(dcast(rb, null + from + to ~ b, value.var = "vs_noise"))
