# DIAGNOSTIC ONLY (not a reported analysis). Run when ablation_oldspec$run.
# Reconstructs the earlier exploratory "old-spec" null to explain why the FPG
# reversion benchmark (expected 18.3% at 0->12m) is not reproduced:
#   raw scale, uncorrected spread; drift = fitted visit fixed effects used
#   directly; no re-simulated selection (no screening, no OGTT exclusion);
#   per-test missingness (arm x baseline stage of that test).
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config()
if (!isTRUE(cfg$ablation_oldspec$run)) quit(save = "no")
log_run(cfg, "91_ablation_oldspec")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
visits <- unlist(cfg$visits); tests <- unlist(cfg$tests)
fitdat <- long[on_med == FALSE]

per_test_dropout <- function(sim, long, visits) {
  fu <- as.character(visits[-1])
  b0 <- long[visit == visits[1] & !is.na(stage), .(id, test, arm, base_stage = stage)]
  don <- merge(b0, dcast(long[visit != visits[1]], id + test ~ visit, value.var = "lost_to_followup"), by = c("id", "test"))
  b <- sim[visit == visits[1], .(sid = id, test, arm, base_stage = stage)]
  dr <- b[, { n <- .N; pool <- don[don$test == .BY$test & don$arm == .BY$arm & don$base_stage %in% .BY$base_stage]
              if (nrow(pool) == 0) pool <- don[don$test == .BY$test & don$arm == .BY$arm]
              cbind(data.table(sid = sid), pool[sample.int(nrow(pool), n, replace = TRUE), fu, with = FALSE]) },
          by = .(test, arm, base_stage)]
  lost <- melt(dr[, c("sid", "test", fu), with = FALSE], id.vars = c("sid", "test"), variable.name = "visit")[value == TRUE]
  lost[, visit := as.numeric(as.character(visit))]
  sim[lost, on = .(id = sid, test, visit), `:=`(value = NA_real_, stage = NA)][]
}

res <- rbindlist(lapply(c("A", "B"), function(ty) {
  fits <- lapply(setNames(tests, tests), function(t) fit_null(fitdat[test == t], ty))
  p <- null_params(fits, cross_moments(fitdat, visits))
  p$mu <- t(sapply(fits, function(f) f$fixef[1] + c(0, f$fixef[-1])))   # fitted drift, used directly
  colnames(p$mu) <- visits
  d <- kdpp_design(long, cfg)
  d$oversample <- 1; d$pass_rate <- 1; d$exclude <- function(b) rep(FALSE, nrow(b))
  d$dropout <- function(sim) per_test_dropout(sim, long, visits)
  rbindlist(lapply(seq_len(cfg$ablation_oldspec$n_sims), function(i) {
    l <- simulate_trial(p, d, cfg$staging)$long
    transition_matrix(l[, arm := "overall"], visits[1], visits[2])[test %in% c("hba1c", "fpg") &
      from == "prediabetes" & to == "normal"][, `:=`(null = paste0("oldspec_", ty), sim = i)]
  }))
}))
obs <- transition_matrix(copy(long)[, arm := "overall"], visits[1], visits[2])[from == "prediabetes" & to == "normal"]
out <- res[, .(expected = mean(pct), lo = quantile(pct, .025), hi = quantile(pct, .975)), by = .(null, test)]
out <- merge(out, obs[, .(test, observed = pct)], by = "test")
fwrite(out, file.path(cfg$paths$outputs, "logs", "ablation_oldspec_reversion_0_12.csv"))
cat("\n== ABLATION (diagnostic): prediabetes -> normal 0->12, old-spec null ==\n"); print(out, digits = 3)
