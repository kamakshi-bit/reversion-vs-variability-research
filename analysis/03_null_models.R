# Stage 3a: fit null models (A, B) per test, estimate between-test
# correlations, calibrate drift, run a pilot simulation. Writes
# outputs/data/null_params.rds and pilot tables.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "03_null_models")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
visits <- unlist(cfg$visits); tests <- unlist(cfg$tests); tdir <- file.path(cfg$paths$outputs, "tables")

fitdat <- long[on_med == FALSE]
n_med_removed <- long[on_med == TRUE & !is.na(value), .N]
writeLines(sprintf("Medicated values excluded from mixed-model fits: %d (person-visits: %d)",
                   n_med_removed, long[on_med == TRUE, uniqueN(paste(id, visit))]),
           file.path(cfg$paths$outputs, "logs", "medicated_excluded_from_fits.txt"))

skew <- long[on_med == FALSE & !is.na(value) & test != "hba1c",
             .(skew_raw = skewness(value), skew_log = skewness(log(value))), by = .(test, visit)]
fwrite(skew, file.path(tdir, "glucose_skewness.csv"))

design <- kdpp_design(long, cfg)
tr <- cfg$trial
target_excl <- tr$n_excluded_diabetes / tr$n_ogtt
params <- list(); fit_tabs <- list(); crosses <- list()
for (sp in names(cfg$null_specs)) {
  spec <- cfg$null_specs[[sp]]; lt <- unlist(spec$log_tests); st <- unlist(spec$scale_tests)
  fd <- to_model_scale(fitdat, lt)
  mom <- cross_moments(fd, visits)
  target <- dcast(fd[!is.na(value), mean(value), by = .(test, visit)], test ~ visit, value.var = "V1")
  target <- as.matrix(target[match(tests, test), -1]); rownames(target) <- tests
  for (ty in c("A", "B")) {
    fits <- lapply(setNames(tests, tests), function(t) fit_null(fd[test == t], ty))
    fit_tabs[[paste(sp, ty)]] <- rbindlist(lapply(tests, function(t) { f <- fits[[t]]
      data.table(spec = sp, null = ty, test = t, scale = if (t %in% lt) "log" else "raw", ok = f$ok,
                 optimiser = f$optimiser, n_obs = f$n_obs, sd_cluster = f$sd_cluster,
                 sd_person = f$sd_person, sd_within = f$sd_resid, phi = f$phi, AIC = f$AIC) }))
    stopifnot(all(sapply(fits, `[[`, "ok")))
    p <- null_params(fits, mom); p$log_tests <- lt
    p <- if (length(st)) with(cfg$scale_search, calibrate_scale(p, design, cfg$staging, target, st,
                              target_excl, lo, hi, steps, cfg$calib_reps, cfg$calib_iters))
         else calibrate_mu(p, design, cfg$staging, target, cfg$calib_reps, cfg$calib_iters)
    p$target <- target
    params[[paste(sp, ty, sep = "_")]] <- p
    crosses[[paste(sp, ty)]] <- p$cross[, `:=`(spec = sp, null = ty)]
  }
}
# ---- Null C: published short-term variability (built on primary A)
nc <- cfg$null_c
bm <- baseline_moments(fitdat, params[[nc$base]]$log_tests, visits[1]); bvar <- bm$var; bmean <- bm$mean
pC <- null_params_published(params[[nc$base]], nc$tests, bvar, bmean)
st <- unlist(cfg$null_specs$primary$scale_tests)
pC <- with(cfg$scale_search, calibrate_scale(pC, design, cfg$staging, params[[nc$base]]$target, st,
                                             target_excl, lo, hi, steps, cfg$calib_reps, cfg$calib_iters))
pC$target <- params[[nc$base]]$target
params[[nc$name]] <- pC
nc_tab <- data.table(test = names(pC$total_cv), total_cv = pC$total_cv, sd_within_fixed = pC$sd_e[names(pC$total_cv)],
                     sd_within_estimated_A = params[[nc$base]]$sd_e[names(pC$total_cv)],
                     baseline_var = bvar[names(pC$total_cv)], sd_cluster = pC$sd_c[names(pC$total_cv)],
                     sd_between = pC$sd_p[names(pC$total_cv)], sd_scale = pC$sd_scale[names(pC$total_cv)],
                     excl_share = pC$excl_share_calibrated)
fwrite(nc_tab, file.path(tdir, "null_c_parameters.csv"))

# ---- Null C-LT: C with the long-term HbA1c analytical CV (HbA1c is not used for
# selection, so C's scale factor is kept and only drift is re-calibrated).
for (nm in names(cfg$null_c_lt)) {
  cvs <- nc$tests; cvs$hba1c$cva <- cfg$null_c_lt[[nm]]$hba1c_cva
  p <- null_params_published(params[[nc$base]], cvs, bvar, bmean)
  p$sd_scale <- pC$sd_scale
  p <- calibrate_mu(p, design, cfg$staging, params[[nc$base]]$target, cfg$calib_reps, cfg$calib_iters)
  p$target <- params[[nc$base]]$target
  params[[nm]] <- p
}

fit_tab <- rbindlist(fit_tabs); cross <- rbindlist(crosses)
fwrite(fit_tab, file.path(tdir, "null_fits.csv")); fwrite(cross, file.path(tdir, "null_cross_test.csv"))
saveRDS(list(params = params, fits = fit_tab), file.path(cfg$paths$outputs, "data", "null_params.rds"))

# ---- pilot
obs_k <- kappa_table(long)[visit == visits[1]]
obs_o <- prediabetes_overlap(long)[visit == visits[1]]
pilot <- rbindlist(lapply(names(params), function(ty) rbindlist(lapply(seq_len(cfg$n_sims_pilot), function(i) {
  s <- simulate_trial(params[[ty]], design, cfg$staging); l <- s$long
  b <- l[visit == visits[1]]
  rbind(kappa_table(l)[visit == visits[1], .(null = ty, sim = i, stat = paste0("kappa_", test_a, "_", test_b), value = kappa)],
        prediabetes_overlap(l)[visit == visits[1], .(null = ty, sim = i, stat = paste0("overlap_", combination), value = n)],
        data.table(null = ty, sim = i, stat = c("n_base_hba1c_diab", "pct_ogtt_excluded", "pct_idrs_pass"),
                   value = c(b[test == "hba1c", sum(stage == "diabetes", na.rm = TRUE)],
                             100 * s$screen[["excluded"]] / s$screen[["passed"]],
                             100 * s$screen[["passed"]] / s$screen[["screened"]])))
}))))
obs <- rbind(obs_k[, .(stat = paste0("kappa_", test_a, "_", test_b), observed = kappa)],
             obs_o[, .(stat = paste0("overlap_", combination), observed = n)],
             data.table(stat = c("n_base_hba1c_diab", "pct_ogtt_excluded", "pct_idrs_pass"),
                        observed = c(tr$n_baseline_hba1c_diabetes, 100 * target_excl,
                                     100 * tr$idrs_pass_rate)))
pil <- pilot[, .(mean = mean(value), lo = quantile(value, .025), hi = quantile(value, .975)), by = .(null, stat)]
pil <- merge(pil, obs, by = "stat", all.x = TRUE)[order(null, stat)]

pil[, miss := fifelse(observed < lo, "obs below", fifelse(observed > hi, "obs above", "inside"))]
fwrite(pil, file.path(tdir, "null_pilot.csv"))
record_numbers(cfg, sd_scale_glucose_primary_A = unname(params$primary_A$sd_scale["fpg"]),
               sd_scale_glucose_primary_B = unname(params$primary_B$sd_scale["fpg"]))

cat("\n== STAGE 3 PILOT ==\n"); cat("Null C parameters:\n"); print(nc_tab, digits = 4)
cat("Medicated values excluded from fits:", n_med_removed, "\n")
cat("Skewness (raw vs log):\n"); print(skew, digits = 3)
print(fit_tab[, -c("AIC")], digits = 3)
cat("Between-test:\n"); print(cross, digits = 3)
for (k in names(params)) cat(k, ": sd_scale =", round(params[[k]]$sd_scale, 3),
  " calibrated excluded share =", round(100 * (params[[k]]$excl_share_calibrated %||% NA), 2), "%\n")
print(pil, digits = 3)
