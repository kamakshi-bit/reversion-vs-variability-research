# Reverters' later-risk test (secondary, added). Among people prediabetic at
# baseline and undiagnosed at 12m: risk of diabetes at 24m (same test) in
# reverters (normal at 12m) vs stayers (prediabetic at 12m). Observed risk ratio
# with a cluster-bootstrap CI, compared with the same ratio in every simulated
# trial under each null. If a null with no lasting change reproduces the lower
# risk of reverters, that lower risk is explained by who reverts, not by lasting
# improvement.
source("R/utils.R"); source_all()
library(data.table)
cfg <- load_config(); log_run(cfg, "09_reverters")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
sims <- readRDS(file.path(cfg$paths$outputs, "data", "sim_summaries.rds"))
visits <- unlist(cfg$visits)
f <- function(d) reverter_risk(with_overall(d), visits)
obs <- f(long)
bt <- cluster_bootstrap(long, cfg$n_boot, f)
q <- function(x, p) as.numeric(quantile(x[is.finite(x)], p))
ci <- bt[, .(rr_lo = q(rr, .025), rr_hi = q(rr, .975), rd_lo = q(rd, .025), rd_hi = q(rd, .975)), by = .(arm, test)]
sims$rr[, rd := risk_rev - risk_stay]
sim <- sims$rr[, .(sim_rr_median = median(rr[is.finite(rr)]), sim_rr_lo = q(rr, .025), sim_rr_hi = q(rr, .975),
                   sim_rd_median = median(rd, na.rm = TRUE), sim_rd_lo = q(rd, .025), sim_rd_hi = q(rd, .975)),
               by = .(null, arm, test)]
sim <- sim[null %in% cfg$reverters$nulls]
out <- merge(merge(obs, ci, by = c("arm", "test")), sim, by = c("arm", "test"), allow.cartesian = TRUE)
out[, `:=`(rr_inside = rr >= sim_rr_lo & rr <= sim_rr_hi, rd_inside = rd >= sim_rd_lo & rd <= sim_rd_hi)]
out[, low_information := d_rev < cfg$reverters$min_events | d_stay < cfg$reverters$min_events]
out[, `:=`(role = fifelse(test == "ohpg", "exploratory", "secondary (added)"), null_label = unlist(cfg$null_labels)[null])]
fwrite(out[arm == "overall"], file.path(cfg$paths$outputs, "tables", "reverters_later_risk.csv"))
fwrite(out[arm != "overall"], file.path(cfg$paths$outputs, "tables", "reverters_later_risk_by_arm.csv"))
o <- obs[arm == "overall"]
do.call(record_numbers, c(list(cfg), setNames(lapply(seq_len(nrow(o)), function(i)
  list(rr = round(o$rr[i], 3), rr_lo = round(ci[arm == "overall" & test == o$test[i], rr_lo], 3),
       rr_hi = round(ci[arm == "overall" & test == o$test[i], rr_hi], 3), rd = round(o$rd[i], 4),
       rd_lo = round(ci[arm == "overall" & test == o$test[i], rd_lo], 4), rd_hi = round(ci[arm == "overall" & test == o$test[i], rd_hi], 4),
       events_rev = o$d_rev[i], n_rev = o$n_rev[i], events_stay = o$d_stay[i], n_stay = o$n_stay[i])),
  paste0("reverter_", o$test))))
cat("\n== REVERTERS' LATER RISK ==\n")
print(out[, .(arm, test, null, rev = sprintf("%d/%d", as.integer(d_rev), as.integer(n_rev)), stay = sprintf("%d/%d", as.integer(d_stay), as.integer(n_stay)),
              rr = sprintf("%.2f [%.2f, %.2f]", rr, rr_lo, rr_hi), sim_rr = sprintf("%.2f [%.2f, %.2f]", sim_rr_median, sim_rr_lo, sim_rr_hi), rr_inside,
              rd = sprintf("%+.3f [%+.3f, %+.3f]", rd, rd_lo, rd_hi), sim_rd = sprintf("%+.3f [%+.3f, %+.3f]", sim_rd_median, sim_rd_lo, sim_rd_hi), rd_inside,
              low_information)][arm == "overall"][order(test, null)])
