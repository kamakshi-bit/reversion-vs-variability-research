# CHARLS step 7: within-person variance of log FPG across the two waves after
# removing drift (wave means), the share explained by published wobble (mean of the
# per-wave fixed within-person variances) and the remainder, with community-bootstrap
# intervals; beside the K-DPP decomposition (2 years vs 4 years).
source("R/utils.R"); source_all("charls")
library(data.table)
cfg <- load_config(); c2 <- cfg$charls
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "25_charls_variance")
set.seed(cfg$seed)
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
np <- readRDS(file.path(c2$outputs, "data", "null_params.rds"))$params
fd <- to_model_scale(fpg[on_med == FALSE], "fpg")
wv <- function(d) data.table(within_var = within_person_variance(d))
vd <- wv(fd); vb <- cluster_bootstrap(fd, c2$n_boot, wv)
out <- rbindlist(lapply(names(cfg$charls$nulls), function(nl) {
  pv <- mean(np[[nl]]$sd_e_visit^2)
  data.table(study = "CHARLS", span = "4 years (CHARLS 2011-2015)", test = "fpg", wobble = nl,
             within_var = vd$within_var, within_lo = quantile(vb$within_var, .025), within_hi = quantile(vb$within_var, .975),
             published_var = pv, share_published = pv / vd$within_var,
             share_lo = quantile(pv / vb$within_var, .025), share_hi = quantile(pv / vb$within_var, .975),
             remainder_var = vd$within_var - pv) }))
kf <- file.path(cfg$paths$outputs, "tables", "variance_decomposition.csv")
if (file.exists(kf)) {
  k <- fread(kf)[, `:=`(study = "K-DPP", span = "2 years (K-DPP 0-24 months)", wobble = cfg$null_c$name)]
  out <- rbind(out, k[, intersect(names(out), names(k)), with = FALSE], fill = TRUE)
}
fwrite(out, file.path(c2$outputs, "tables", "variance_decomposition_with_kdpp.csv"))
record_charls(cfg, share_within_var_published = lapply(split(out[study == "CHARLS"], by = "wobble"), function(r)
  list(value = round(r$share_published, 3), lo = round(r$share_lo, 3), hi = round(r$share_hi, 3))))
cat("\n== Variance decomposition ==\n"); print(out, digits = 3)
