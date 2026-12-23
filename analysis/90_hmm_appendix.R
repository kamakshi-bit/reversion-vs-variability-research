# Appendix (documented negative result). Runs only when run_hmm_appendix: true.
# Per test, a 3-state continuous-time hidden Markov model (msm) with
# misclassification between adjacent stages: true stages normal / prediabetes /
# diabetes with transitions between adjacent states in both directions, and the
# observed stage allowed to be misclassified into an adjacent stage. Fitted once
# with default settings (not tuned). Identifiability is judged by (1) whether the
# Hessian is invertible (msm foundse) and (2) simulation recovery: data simulated
# from the fitted model with the K-DPP design are refitted and estimates compared.
source("R/utils.R"); source_all()
library(data.table)
cfg <- load_config()
if (!isTRUE(cfg$run_hmm_appendix)) quit(save = "no")
log_run(cfg, "90_hmm_appendix")
set.seed(cfg$seed)
long <- readRDS(file.path(cfg$paths$outputs, "data", "kdpp_long.rds"))
h <- cfg$hmm
# msm orders free parameters row-wise within the Q matrix, then the E matrix.
PAR_LABELS <- c("q12 normal->prediabetes", "q21 prediabetes->normal", "q23 prediabetes->diabetes",
                "q32 diabetes->prediabetes", "e12 true normal observed prediabetes",
                "e21 true prediabetes observed normal", "e23 true prediabetes observed diabetes",
                "e32 true diabetes observed prediabetes")
Q <- rbind(c(0, .1, 0), c(.1, 0, .1), c(0, .1, 0))
E <- rbind(c(0, .1, 0), c(.1, 0, .1), c(0, .1, 0))

fit <- function(d) tryCatch(suppressWarnings(msm::msm(state ~ years, subject = id, data = d, qmatrix = Q, ematrix = E,
                                                    control = list(maxit = h$maxit))), error = function(e) e)
summ <- function(m) {
  if (inherits(m, "error")) return(list(ok = FALSE, foundse = FALSE, msg = conditionMessage(m), est = NULL))
  op <- m$paramdata$optpars
  est <- stats::setNames(m$estimates.t[op], PAR_LABELS[seq_along(op)])
  list(ok = TRUE, foundse = isTRUE(m$foundse), msg = "", est = est, loglik = -m$minus2loglik / 2,
       conv = m$opt$convergence)
}
res <- list(); rec <- list()
for (t in unlist(cfg$tests)) {
  d <- long[test == t & !is.na(stage), .(id = as.integer(factor(id)), years = visit / 12, state = as.integer(stage))][order(id, years)]
  d <- d[, if (.N >= 2) .SD, by = id]
  s <- summ(fit(d))
  res[[t]] <- data.table(test = t, n_people = uniqueN(d$id), n_obs = nrow(d), fitted = s$ok,
                         hessian_invertible = s$foundse, optimiser_code = if (s$ok) s$conv else NA,
                         loglik = if (s$ok) s$loglik else NA, message = s$msg)
  if (s$ok) {
    m0 <- fit(d)
    reps <- rbindlist(lapply(seq_len(h$n_recovery), function(r) {
      sim <- tryCatch(msm::simmulti.msm(as.data.frame(d[, .(subject = id, time = years)]), qmatrix = msm::qmatrix.msm(m0, ci = "none"),
                                        ematrix = msm::ematrix.msm(m0, ci = "none")), error = function(e) NULL)
      if (is.null(sim)) return(data.table(rep = r, ok = FALSE, foundse = FALSE))
      sim <- data.table(id = sim$subject, years = sim$time, state = sim$obs)
      ms <- summ(fit(sim))
      out <- data.table(rep = r, ok = ms$ok, foundse = ms$foundse)
      if (ms$ok && length(ms$est) == length(s$est)) out[, (names(s$est)) := as.list(ms$est)]
      out
    }), fill = TRUE)
    truth <- s$est
    pc <- intersect(names(s$est), names(reps))
    if (length(pc)) {
      rr <- melt(reps[ok == TRUE, c("rep", pc), with = FALSE], id.vars = "rep")
      rr[, truth := truth[as.character(variable)]]
      rec[[t]] <- rr[, .(test = t, truth = truth[1], median_est = median(value), rel_bias_pct = 100 * (median(value) / truth[1] - 1),
                          iqr_ratio = IQR(value) / truth[1]), by = variable]
    }
    res[[t]][, `:=`(recovery_reps = h$n_recovery, recovery_fitted = reps[ok == TRUE, .N], recovery_hessian_ok = reps[foundse == TRUE, .N])]
  }
}
res <- rbindlist(res, fill = TRUE); rec <- rbindlist(rec)
fwrite(res, file.path(cfg$paths$outputs, "tables", "appendix_hmm_fits.csv"))
fwrite(rec, file.path(cfg$paths$outputs, "tables", "appendix_hmm_recovery.csv"))
cat("\n== HMM APPENDIX ==\n"); print(res); print(rec, digits = 3)

fmt <- function(x) formatC(x, digits = 3, format = "g")
md <- c("# Appendix: per-test misclassification hidden Markov model (documented negative result)", "",
  "**What was fitted.** For each test separately, a three-state continuous-time hidden Markov model",
  "(R package msm) of true stage (normal, prediabetes, diabetes), with transitions between adjacent",
  "stages in both directions (4 rates) and misclassification of the observed stage into an adjacent",
  "stage (4 probabilities). Data: every staged K-DPP visit (0, 12, 24 months; time in years). The model",
  "was fitted once with msm defaults (initial rates 0.1, misclassification 0.1); it was not tuned.", "",
  "**Identifiability checks.** (1) Whether the optimiser returned an invertible Hessian (msm `foundse`).",
  sprintf("(2) Simulation recovery: %d datasets simulated from the fitted model on the K-DPP visit design,", h$n_recovery),
  "refitted, and the median estimate compared with the value used to simulate.", "",
  "## Fits", "", knitr_free_md(res[, .(test, n_people, n_obs, fitted, hessian_invertible, recovery_fitted, recovery_hessian_ok, message = gsub("\n", " ", message))]), "")
if (nrow(rec)) md <- c(md, "## Simulation recovery", "",
  knitr_free_md(rec[, .(test, parameter = variable, simulated_from = fmt(truth), median_refit = fmt(median_est), relative_bias_pct = fmt(rel_bias_pct))]), "")
md <- c(md, "## Why it is not identifiable on K-DPP",
  "With three visits per person, each person contributes at most two transitions. A change of observed",
  "stage can be explained equally well by a true transition or by misclassification at either visit;",
  "the data cannot separate the two without many more repeated measures per person, or external",
  "information on measurement error. The evidence: the model fails to start for HbA1c and FPG",
  "(non-finite likelihood at the default starting values), and for 2hPG it converges without an",
  "invertible Hessian; refits of data simulated from the fitted 2hPG model mostly recover the",
  "misclassification probabilities but not the transition rates, with several estimates off by orders",
  "of magnitude. This is reported as a documented negative result and motivates the simulation-based",
  "no-true-change nulls used in the main analysis.")
writeLines(md, file.path(cfg$paths$outputs, "tables", "appendix_hmm.md"))
record_numbers(cfg, hmm_tests_failed_to_fit = res[fitted == FALSE, .N],
               hmm_ohpg_recovery_hessian_ok = res[test == "ohpg", recovery_hessian_ok], hmm_recovery_reps = h$n_recovery)
