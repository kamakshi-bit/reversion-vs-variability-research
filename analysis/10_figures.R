# Figures F1-F6 (PDF and 300-dpi PNG) in outputs/figures/.
source("R/utils.R"); source_all()
library(data.table); library(ggplot2)
cfg <- load_config(); log_run(cfg, "10_figures")
od <- file.path(cfg$paths$outputs); tdir <- file.path(od, "tables"); fdir <- file.path(od, "figures")
dir.create(fdir, showWarnings = FALSE)
long <- readRDS(file.path(od, "data", "kdpp_long.rds")); tr <- cfg$trial; visits <- unlist(cfg$visits)
mainnulls <- c("primary_A", "primary_B", "published_C")

# ---- F1 participant flow and attrition
fu <- long[, .(any = any(!is.na(value))), by = .(id, arm, visit)][any == TRUE, .N, by = .(arm, visit)]
flow <- rbind(
  data.table(step = 1, arm = "all", label = sprintf("Screened with IDRS\nn = %s", format(tr$n_screened, big.mark = ","))),
  data.table(step = 2, arm = "all", label = sprintf("IDRS >= %d\nn = %s (%.1f%%)", tr$idrs_threshold, format(tr$n_idrs_pass, big.mark = ","), 100 * tr$idrs_pass_rate)),
  data.table(step = 3, arm = "all", label = sprintf("Baseline OGTT\nn = %s; excluded with diabetes n = %d", format(tr$n_ogtt, big.mark = ","), tr$n_excluded_diabetes)),
  data.table(step = 4, arm = "all", label = sprintf("Enrolled n = %s in %d clusters", format(tr$n_enrolled, big.mark = ","), tr$n_clusters)),
  rbindlist(lapply(unlist(cfg$arms), function(a) data.table(step = 5:7, arm = a, label = c(
    sprintf("%s\nn = %d", tools::toTitleCase(a), long[arm == a & visit == 0, uniqueN(id)]),
    sprintf("12 months: any test\nn = %d", fu[arm == a & visit == visits[2], N]),
    sprintf("24 months: any test\nn = %d\n(2hPG missing by design: %d)", fu[arm == a & visit == visits[3], N],
            long[arm == a & missing_by_design == TRUE, uniqueN(id)]))))))
flow[, x := fifelse(arm == "all", 0, fifelse(arm == cfg$arms[[1]], -1, 1))]
fwrite(flow, file.path(tdir, "F1_flow_data.csv"))
p1 <- ggplot(flow, aes(x, -step)) + geom_label(aes(label = label), size = 2.8, label.padding = unit(0.3, "lines")) +
  geom_segment(data = flow[step < 7 & step != 4, .(x, y = -step - 0.3, yend = -step - 0.7)], aes(x = x, xend = x, y = y, yend = yend),
               arrow = arrow(length = unit(0.15, "cm"))) +
  geom_segment(data = data.table(x = 0, xend = c(-1, 1)), aes(x = x, xend = xend, y = -4.3, yend = -4.7), arrow = arrow(length = unit(0.15, "cm"))) +
  scale_x_continuous(limits = c(-1.8, 1.8)) + theme_void()
save_fig(p1, "F1_flow", fdir, 7, 7)

# ---- F2 observed vs expected per test and interval under A, B, C
ex <- fread(file.path(tdir, "excess_all_cells.csv"))[arm == "overall" & null %in% mainnulls &
        from == "prediabetes" & to != "prediabetes"]
ex[, cell := sprintf("%s %s", fifelse(to == "normal", "Reversion", "Progression"), interval)]
obs2 <- unique(ex[, .(test, cell, pct = obs_pct)])[, null := "observed"]
d2 <- rbind(ex[, .(test, cell, null, pct = exp_pct, lo = exp_lo, hi = exp_hi)], obs2[, .(test, cell, null, pct, lo = NA, hi = NA)])
d2[, `:=`(test = factor(TEST_NAMES[test], TEST_NAMES), null = factor(null, names(NULL_NAMES)))]
d2[, ypos := as.numeric(factor(cell)) + c(observed = 0, primary_A = 0.18, primary_B = 0.33, published_C = -0.2)[as.character(null)]]
p2 <- ggplot(d2, aes(pct, ypos, colour = null, shape = null)) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, na.rm = TRUE) + geom_point(size = 2, fill = "white") +
  facet_wrap(~ test, nrow = 1, scales = "free_x") +
  scale_y_continuous(breaks = seq_along(levels(factor(ex$cell))), labels = levels(factor(ex$cell))) +
  scale_colour_manual(values = PAL, labels = NULL_NAMES, name = NULL) + scale_shape_manual(values = SHAPES, labels = NULL_NAMES, name = NULL) +
  labs(x = "% of people prediabetic at the start of the interval (expected: mean and 95% interval over simulations)", y = NULL) + theme_paper()
save_fig(p2, "F2_observed_vs_expected", fdir, 9, 4)

# ---- F3 variance decomposition
vd <- fread(file.path(tdir, "variance_decomposition.csv"))
d3 <- rbind(vd[, .(test, part = "short_term", share = share_published)], vd[, .(test, part = "remainder", share = 1 - share_published)])
d3[, test := factor(TEST_NAMES[test], TEST_NAMES)]
p3 <- ggplot(d3, aes(test, 100 * share, fill = part)) + geom_col(colour = "black", width = 0.6) +
  geom_errorbar(data = vd[, .(test = factor(TEST_NAMES[test], TEST_NAMES), lo = 100 * share_lo, hi = 100 * share_hi)],
                aes(x = test, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.15) +
  scale_fill_manual(values = PAL, labels = c(short_term = "Published short-term variability (test + biological)",
                                             remainder = "Remainder (real individual change and anything else)"), name = NULL) +
  labs(x = NULL, y = "% of observed within-person variance across visits") + theme_paper()
save_fig(p3, "F3_variance_decomposition", fdir, 6, 4.5)

# ---- F4 tipping point
tg <- fread(file.path(tdir, "tipping_point_grid.csv"))
cur <- fread(file.path(tdir, "null_c_parameters.csv"))
cmp <- fread(file.path(tdir, "tipping_point_comparators.csv"))[!is.na(cv)]
tg[, cell := sprintf("%s %s", fifelse(to == "normal", "Reversion", "Progression"), interval)]
tg[, test := factor(TEST_NAMES[test], TEST_NAMES)]
marks <- rbind(cur[test %in% c("hba1c", "fpg"), .(test, cv = total_cv, what = "Null C (published short-term)")],
               cmp[, .(test, cv, what = fifelse(role == "main comparator", "C-LT (long-term lab CV)", "Reference: T2D visit-to-visit (includes real change)"))])
marks[, test := factor(TEST_NAMES[test], TEST_NAMES)]
p4 <- ggplot(tg, aes(100 * cv, excess, linetype = cell, shape = cell)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_linerange(aes(ymin = excess_lo, ymax = excess_hi), position = position_dodge(width = 0.08), colour = "grey40") +
  geom_line() + geom_point(size = 1.6) +
  geom_vline(data = marks, aes(xintercept = 100 * cv, colour = what), linewidth = 0.7) +
  facet_wrap(~ test, scales = "free") +
  scale_colour_manual(values = c("#009E73", "#CC79A7", "#999999"), name = NULL) +
  labs(x = "Assumed within-person total CV (%)", y = "Excess transitions, percentage points (95% interval)", linetype = NULL, shape = NULL) +
  theme_paper() + guides(colour = guide_legend(nrow = 3, order = 2), linetype = guide_legend(nrow = 3, order = 1), shape = guide_legend(nrow = 3, order = 1))
save_fig(p4, "F4_tipping_point", fdir, 9, 5)

# ---- F5 reverters RR and RD vs null distributions
sims <- readRDS(file.path(od, "data", "sim_summaries.rds"))$rr[arm == "overall" & null %in% cfg$reverters$nulls]
sims[, rd := risk_rev - risk_stay]
rv <- fread(file.path(tdir, "reverters_later_risk.csv"))
ob <- unique(rv[, .(test, rr, rr_lo, rr_hi, rd, rd_lo, rd_hi)])
d5 <- rbind(sims[is.finite(rr), .(test, null, measure = "Risk ratio", value = rr)], sims[, .(test, null, measure = "Risk difference", value = rd)])
o5 <- rbind(ob[, .(test, measure = "Risk ratio", value = rr, lo = rr_lo, hi = rr_hi)], ob[, .(test, measure = "Risk difference", value = rd, lo = rd_lo, hi = rd_hi)])
for (d in list(d5, o5)) d[, test := factor(TEST_NAMES[test], TEST_NAMES)]
d5[, null := factor(NULL_NAMES[null], NULL_NAMES)]
p5 <- ggplot(d5, aes(null, value)) +
  geom_rect(data = o5, aes(ymin = lo, ymax = hi), xmin = -Inf, xmax = Inf, inherit.aes = FALSE, fill = "grey85") +
  geom_hline(data = o5, aes(yintercept = value), linewidth = 0.8) +
  geom_boxplot(aes(fill = null), outlier.size = 0.3, width = 0.6, coef = Inf) +
  facet_grid(measure ~ test, scales = "free_y") + scale_fill_grey(start = 0.95, end = 0.35, name = "Simulated under") +
  labs(x = NULL, y = "Reverters vs stayers, diabetes at 24 months (line: observed; band: 95% CI)") +
  theme_paper() + theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig(p5, "F5_reverters", fdir, 9, 6)

# ---- F6 agreement at baseline (UpSet-style)
ov <- fread(file.path(tdir, "prediabetes_overlap.csv"))[visit == visits[1] & combination != "none"]
tests <- unlist(cfg$tests)
ov[, combination := factor(combination, combination[order(-n)])]
mat <- ov[, .(test = tests, member = sapply(tests, function(t) t %in% strsplit(as.character(combination), "&")[[1]])), by = combination]
mat[, test := factor(TEST_NAMES[test], rev(TEST_NAMES))]
fwrite(ov, file.path(tdir, "F6_overlap_data.csv"))
pa <- ggplot(ov, aes(combination, n)) + geom_col(fill = "grey30") + geom_text(aes(label = n), vjust = -0.3, size = 3) +
  labs(x = NULL, y = sprintf("People prediabetic (n = %d with all three tests)", ov$n_complete[1])) + theme_paper() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
pb <- ggplot(mat, aes(combination, test)) + geom_point(aes(shape = member), size = 3) +
  geom_line(data = mat[member == TRUE], aes(group = combination)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") + labs(x = NULL, y = NULL) + theme_paper()
save_fig(function() { grid::grid.newpage(); lay <- grid::grid.layout(2, 1, heights = grid::unit(c(3, 1.3), "null"))
  grid::pushViewport(grid::viewport(layout = lay))
  print(pa, vp = grid::viewport(layout.pos.row = 1)); print(pb, vp = grid::viewport(layout.pos.row = 2)) },
  "F6_agreement_upset", fdir, 7, 5)
cat("figures written:", length(list.files(fdir, "\\.(pdf|png)$")), "\n")
