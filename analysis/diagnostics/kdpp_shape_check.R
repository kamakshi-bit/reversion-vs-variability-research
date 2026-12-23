# Diagnostics only (not part of run_all.R): shape of baseline values in the K-DPP
# analysis sample, and observed vs simulated baseline deciles (model scale) under
# Nulls A, B, C (first 200 simulations, same seeds as analysis/04_simulate.R).
source("R/utils.R"); source_all("kdpp")
library(data.table)
cfg <- load_config()
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
np <- readRDS(file.path(cfg$paths$outputs, "data", "null_params.rds"))$params
design <- kdpp_design(long, cfg)
sk <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / sd(x)^3 }
ku <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^4) / var(x)^2 }
lt <- np$primary_A$log_tests
b <- to_model_scale(long[visit == 0 & on_med == FALSE & !is.na(value)], lt)
shape <- b[, .(n = .N, scale = fifelse(test[1] %in% lt, "log", "raw"), skew = sk(value), kurtosis = ku(value)), by = test]
dq <- function(x) as.list(setNames(quantile(x, 1:9 / 10, na.rm = TRUE), paste0("p", 1:9 * 10)))
obs <- b[, dq(value), by = test]
nulls <- c("primary_A", "primary_B", cfg$null_c$name)
RNGkind("L'Ecuyer-CMRG")
sim <- rbindlist(lapply(nulls, function(nl) { k <- match(nl, names(np))
  rbindlist(parallel::mclapply(1:200, mc.cores = cfg$n_cores, function(i) {
    set.seed(cfg$seed + 10000 * k + i)
    l <- to_model_scale(simulate_trial(np[[nl]], design, cfg$staging)$long, lt)
    l[visit == 0 & !is.na(value), dq(value), by = test][, sim := i] }))[, null := nl] }))
m <- melt(sim, id.vars = c("test", "sim", "null"), variable.name = "decile")
s <- m[, .(sim_lo = quantile(value, .025), sim_hi = quantile(value, .975)), by = .(null, test, decile)]
o <- melt(obs, id.vars = "test", variable.name = "decile", value.name = "observed")
res <- merge(s, o, by = c("test", "decile"))[, inside := observed >= sim_lo & observed <= sim_hi]
fwrite(shape, file.path(cfg$paths$outputs, "tables", "diag_kdpp_baseline_shape.csv"))
fwrite(res, file.path(cfg$paths$outputs, "tables", "diag_kdpp_baseline_deciles.csv"))
print(shape, digits = 3)
print(res[, .(n_outside = sum(!inside), deciles_outside = paste(decile[!inside], collapse = " ")), by = .(null, test)])
