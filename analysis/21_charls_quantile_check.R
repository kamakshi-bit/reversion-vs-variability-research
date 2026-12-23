# CHARLS step 4 (pre-specified, logged in decisions.md before running): is the
# 2011 -> 2015 FPG shift constant on the log scale? Slope b of the 2015 log-FPG
# deciles on the 2011 deciles, community-bootstrap 95% CI. This cannot separate
# lab change from ageing; it only tests whether a constant shift is adequate.
source("R/utils.R"); source_all("charls")
library(data.table); library(ggplot2)
cfg <- load_config(); c2 <- cfg$charls; v <- unlist(c2$visits)
lcfg <- cfg; lcfg$paths$outputs <- c2$outputs; log_run(lcfg, "21_charls_quantile_check")
set.seed(cfg$seed)
fpg <- readRDS(file.path(c2$outputs, "data", "charls.rds"))$fpg
s <- fpg[hist11 == FALSE][, if (all(!is.na(value))) .SD, by = id]     # fasting & >= 40 at both, no 2011 history
probs <- 1:9 / 10
dec <- function(d) { q <- d[, .(q = quantile(log(value), probs)), by = visit]
  list(q11 = q[visit == v[1], q], q15 = q[visit == v[2], q]) }
slope <- function(d) { x <- dec(d); unname(coef(lm(x$q15 ~ x$q11))[2]) }
b <- slope(s)
bb <- vapply(seq_len(c2$n_boot), function(i) slope(resample_clusters(s)), 0)
res <- data.table(n_people = uniqueN(s$id), n_communities = uniqueN(s$cluster), b = b,
                  lo = quantile(bb, .025), hi = quantile(bb, .975))
res[, ci_includes_1 := lo <= 1 & hi >= 1]
res[, rule := fifelse(ci_includes_1, "constant log shift adequate: wave effect absorbs it; 6(b) is a sensitivity",
                      "slope differs from 1: FPG cells above/below only if kept at both CI ends of b (6(b) recalibration)")]
fwrite(res, file.path(c2$outputs, "tables", "fpg_quantile_check.csv"))
x <- dec(s)
qq <- data.table(p = probs, q2011 = exp(x$q11), q2015 = exp(x$q15))
fwrite(qq, file.path(c2$outputs, "tables", "fpg_quantile_deciles.csv"))
p <- ggplot(qq, aes(q2011, q2015)) + geom_abline(slope = 1, intercept = mean(x$q15 - x$q11), linetype = 2, colour = PAL[["remainder"]]) +
  geom_point(shape = 21, fill = PAL[["primary_A"]], size = 2) + scale_x_log10() + scale_y_log10() +
  labs(x = "2011 fasting glucose decile (mg/dL, log axis)", y = "2015 decile (mg/dL, log axis)",
       title = sprintf("CHARLS FPG deciles, slope b = %.3f [%.3f, %.3f]", b, res$lo, res$hi),
       subtitle = "Dashed: constant log shift (slope 1). No diabetes history at 2011; fasting and >= 40 mg/dL at both waves") +
  theme_paper()
save_fig(p, "charls_fpg_qq", file.path(c2$outputs, "figures"), 6, 5)
record_charls(cfg, quantile_slope_b = list(value = round(b, 4), lo = round(res$lo, 4), hi = round(res$hi, 4)),
              quantile_ci_includes_1 = res$ci_includes_1)
cat("\n== FPG quantile check ==\n"); print(res); print(qq, digits = 4)
