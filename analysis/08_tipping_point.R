# Null C tipping point (secondary, added after calibration). For every HbA1c and
# FPG primary cell classified "above" under Null C, raise that test's fixed
# within-person total CV on a grid until the combined excess interval includes 0,
# or until the CV reaches the within-person SD implied by Null A. Between-person
# variance = observed baseline variance - cluster - within, as in Null C. For FPG
# the selection scale factor is re-calibrated at every grid point; for HbA1c (not
# used for selection) the scale factor is kept and only drift is re-calibrated.
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "08_tipping_point")
RNGkind("L'Ecuyer-CMRG"); set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
np <- readRDS(file.path(cfg$paths$outputs, "data", "null_params.rds"))$params
visits <- unlist(cfg$visits); arms <- unlist(cfg$arms); tp <- cfg$tipping; nc <- cfg$null_c
ex <- fread(file.path(cfg$paths$outputs, "tables", "excess_all_cells.csv"))
boot <- readRDS(file.path(cfg$paths$outputs, "data", "boot_observed_tm.rds"))
obs <- transition_matrices(with_overall(long), visits)
design <- kdpp_design(long, cfg)
base <- np[[nc$base]]; pC0 <- np[[nc$name]]
bm <- baseline_moments(long[on_med == FALSE], base$log_tests, visits[1])
target_excl <- cfg$trial$n_excluded_diabetes / cfg$trial$n_ogtt
prim <- rbindlist(lapply(cfg$primary$transitions, function(x) data.table(from = x[[1]], to = x[[2]])))
cells <- ex[null == nc$name & arm == "overall" & vs_noise == "above" & test %in% unlist(cfg$primary$tests) &
            paste(from, to) %in% prim[, paste(from, to)], .(test, interval, from, to)]
cur_cv <- pC0$total_cv
cap_cv <- c(hba1c = base$sd_e[["hba1c"]] / bm$mean[["hba1c"]],                  # raw scale: SD / mean
            fpg = sqrt(exp(base$sd_e[["fpg"]]^2) - 1))                          # log scale
grid <- rbindlist(lapply(unique(cells$test), function(t)
  data.table(test = t, cv = seq(cur_cv[[t]] + tp$step[[t]], cap_cv[[t]] + 1e-9, by = tp$step[[t]]))))

eval_point <- function(t, cv, seed) {
  set.seed(seed)
  cvs <- nc$tests; cvs[[t]] <- list(total_cv = cv)
  p <- null_params_published(base, cvs, bm$var, bm$mean)
  if (t %in% base$log_tests) {
    p <- with(tp$scale_search, calibrate_scale(p, design, cfg$staging, pC0$target, unlist(cfg$null_specs$primary$scale_tests),
                                               target_excl, lo, hi, steps, cfg$calib_reps, cfg$calib_iters))
  } else {
    p$sd_scale <- pC0$sd_scale
    p <- calibrate_mu(p, design, cfg$staging, pC0$target, cfg$calib_reps, cfg$calib_iters)
  }
  sims <- rbindlist(lapply(seq_len(tp$n_sims), function(i)
    transition_matrices(with_overall(simulate_trial(p, design, cfg$staging)$long), visits)[, sim := i]))
  r <- analyse_excess(obs, boot, sims, arms)$ex
  merge(r[arm == "overall"], cells[test == t], by = c("test", "interval", "from", "to"))[, .(test, interval, from, to, cv,
        exp_pct, excess, excess_lo, excess_hi, vs_noise)]
}
res <- rbindlist(parallel::mclapply(seq_len(nrow(grid)), mc.cores = cfg$n_cores, function(g)
  eval_point(grid$test[g], grid$cv[g], cfg$seed + g)))
fwrite(res, file.path(cfg$paths$outputs, "tables", "tipping_point_grid.csv"))
tip <- res[vs_noise != "above", .(tipping_cv = min(cv)), by = .(test, interval, from, to)]
tip <- merge(cells, tip, by = c("test", "interval", "from", "to"), all.x = TRUE)
tip[, `:=`(current_cv = cur_cv[test], cap_cv = cap_cv[test])]
tip[, ratio := tipping_cv / current_cv]
tip[, note := fifelse(is.na(tipping_cv), "still above at the Null A-implied CV", "")]
tip[, label := "secondary (added after calibration)"]
fwrite(tip, file.path(cfg$paths$outputs, "tables", "tipping_point.csv"))
do.call(record_numbers, c(list(cfg), setNames(lapply(seq_len(nrow(tip)), function(i)
  list(tipping_cv = tip$tipping_cv[i], ratio = round(tip$ratio[i], 2))),
  sprintf("tipping_%s_%s_%s", tip$test, tip$to, gsub("->", "_", tip$interval)))))
# Comparators. Main: the C-LT total HbA1c CV (long-term D-10 analytical CV).
# Reference only: visit-to-visit HbA1c variability in type 2 diabetes.
np_lt <- np[names(cfg$null_c_lt)]
comp <- rbind(
  rbindlist(lapply(names(np_lt), function(nm) data.table(test = "hba1c", comparator = cfg$null_labels[[nm]],
    cv = np_lt[[nm]]$total_cv[["hba1c"]], role = "main comparator",
    source = "CVI 1.2% (doi:10.1515/almed-2020-0029) + long-term D-10 CVA (doi:10.1093/labmed/lmag052)"))),
  data.table(test = "hba1c", comparator = "visit-to-visit variability in type 2 diabetes, includes real change; not a measure of short-term wobble",
             cv = cfg$tipping$reference$hba1c_t2d_cv, role = "reference only", source = "doi:10.1371/journal.pone.0289085"),
  data.table(test = "fpg", comparator = "no citable long-term analytical CV for Roche hexokinase glucose found",
             cv = NA_real_, role = "none", source = ""))
fwrite(comp, file.path(cfg$paths$outputs, "tables", "tipping_point_comparators.csv"))
cat("\n== TIPPING POINT (Null C) ==\n"); print(tip, digits = 3); print(comp, digits = 3)
