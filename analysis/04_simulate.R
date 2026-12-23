# Stage 3b: simulate n_sims trials under every null. Per simulation, keep the
# transition matrices (primary and every sensitivity variant), cumulative
# progression, completeness, 12m glucose diagnoses and calibration statistics.
# Each simulation has its own seed (seed + 10000 * null index + sim).
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config(); log_run(cfg, "04_simulate")
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
np <- readRDS(file.path(cfg$paths$outputs, "data", "null_params.rds"))$params
visits <- unlist(cfg$visits); probs <- unlist(cfg$calibration_probs)
design <- kdpp_design(long, cfg)
variants <- sensitivity_variants(cfg)

summarise_sim <- function(l) {
  sv <- rbindlist(lapply(names(variants), function(nm) {
    x <- variants[[nm]](l); transition_matrices(with_overall(x$data), x$visits)[, variant := nm] }))
  list(tm = transition_matrices(with_overall(l), visits),
       sens = sv,
       cp = cumulative_progression(with_overall(l), visits),
       comp = l[!is.na(stage), .(n = uniqueN(visit)), by = .(id, test)][n == length(visits), .N, by = test],
       mbd = l[, .(n_12m_glucose_diagnosis = uniqueN(id[mbd_group])), by = arm][, rbind(.SD, data.table(arm = "overall", n_12m_glucose_diagnosis = sum(n_12m_glucose_diagnosis)))],
       calib = calibration_stats(l, visits, probs),
       rr = reverter_risk(with_overall(l), visits))
}
parts <- c("tm", "sens", "cp", "comp", "mbd", "calib", "rr")
RNGkind("L'Ecuyer-CMRG")   # safe parallel streams; each simulation still sets its own seed
res <- lapply(seq_along(np), function(k) {
  out <- parallel::mclapply(seq_len(cfg$n_sims), mc.cores = cfg$n_cores, mc.preschedule = TRUE, function(i) {
    set.seed(cfg$seed + 10000 * k + i)
    s <- summarise_sim(simulate_trial(np[[k]], design, cfg$staging)$long)
    lapply(s, function(x) x[, sim := i])
  })
  lapply(setNames(parts, parts), function(x) rbindlist(lapply(out, `[[`, x))[, null := names(np)[k]])
})
sims <- lapply(setNames(parts, parts), function(x) rbindlist(lapply(res, `[[`, x)))
saveRDS(sims, file.path(cfg$paths$outputs, "data", "sim_summaries.rds"))

comp <- sims$comp[, .(mean = mean(N), lo = quantile(N, .025), hi = quantile(N, .975)), by = .(null, test)]
fwrite(comp, file.path(cfg$paths$outputs, "tables", "sim_complete_visits.csv"))
cat("\n== Simulated people with all three visits (observed 869 / 870 / 784) ==\n"); print(comp)
