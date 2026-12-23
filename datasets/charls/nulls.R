# CHARLS two-wave Null C / C-LT parameters (FPG, log scale). Built on the general
# functions in R/null_models.R; only the wave-specific analytical CV is new.

#' Null parameters with within-person SD fixed per wave from published CVs.
#' total CV per wave = sqrt(cvi^2 + cva_wave^2); log-scale SD = sqrt(log(1 + cv^2)).
#' Between-person variance = observed baseline variance - cluster - baseline-wave within.
#' @param base null_params from a fitted Null A (one test). @param cvi Biological CV.
#' @param cva Named per-visit analytical CVs. @param base_var Observed baseline variance (log scale).
#' @param test Test name. @return null_params with sd_e_visit; stops if between-person variance <= 0.
charls_null_params <- function(base, cvi, cva, base_var, test = "fpg") {
  p <- base
  tot <- sqrt(cvi^2 + unlist(cva)^2)
  sde <- sqrt(log(1 + tot^2))
  b <- base_var - p$sd_c[[test]]^2 - sde[[1]]^2
  if (!is.finite(b) || b <= 0) stop("CHARLS Null C: non-positive between-person variance (", signif(b, 3), ")")
  p$sd_p[[test]] <- sqrt(b); p$sd_e[[test]] <- sde[[1]]
  p$sd_e_visit <- matrix(sde, nrow = 1, dimnames = list(test, names(cva)))
  p$phi[] <- 0; p$sd_scale[] <- 1
  p$total_cv_visit <- tot
  p
}

#' Fit the two-wave Null A for one test and return params (no cross-test moments).
#' @param fd Long table on the model scale, medicated rows removed. @param log_tests Log-scale tests.
charls_base_params <- function(fd, log_tests) {
  t <- as.character(unique(fd$test))
  f <- fit_null(fd, "A"); stopifnot(f$ok)
  mom <- data.table::data.table(test_a = character(), test_b = character(), lag = integer(), cov = numeric())
  p <- null_params(stats::setNames(list(f), t), mom); p$log_tests <- log_tests
  p$fit <- f
  p
}

#' Observed means on the model scale per test x visit (calibration target for drift).
#' @param fd Model-scale long table. @param tests Tests. @param visits Visits.
charls_target <- function(fd, tests, visits) {
  m <- fd[!is.na(value), mean(value), by = .(test, visit)]
  out <- matrix(NA_real_, length(tests), length(visits), dimnames = list(tests, as.character(visits)))
  out[cbind(as.character(m$test), as.character(m$visit))] <- m$V1
  out
}

#' Two-sided p for excess from paired bootstrap-simulation draws, per cell.
#' @param pairs analyse_excess(...)$pairs. @return KEYS + p.
charls_excess_p <- function(pairs) {
  pairs[!is.na(d), .(p = min(1, 2 * min(mean(d <= 0), mean(d >= 0)))), by = KEYS]
}

#' Add the pre-specified two-component deconvolution mixture for the between-person
#' level (decisions.md, "CHARLS FPG misfit"), with a 3-component fit as a check only.
#' @param p null params. @param y Observed 2011 values (model scale) of the null-fitting sample.
#' @param s_w The null's 2011 within-person SD. @param test Test name.
charls_add_mixture <- function(p, y, s_w, test = "fpg") {
  m2 <- fit_level_mixture(y, s_w, 2); m3 <- fit_level_mixture(y, s_w, 3)
  p$level_mix <- stats::setNames(list(m2), test)
  p$mix_check <- list(k2 = m2, k3 = m3)
  p
}

#' Acceptance rule: observed 2011 deciles of log FPG and the observed at-risk count
#' (prediabetic at 2011 with a 2015 value) inside the 95% simulation intervals.
#' @param sim_dec Simulated deciles (sim, decile, value). @param obs_dec Observed (decile, observed).
#' @param sim_ar Simulated at-risk counts. @param obs_ar Observed count.
charls_acceptance <- function(sim_dec, obs_dec, sim_ar, obs_ar) {
  d <- merge(sim_dec[, .(sim_lo = stats::quantile(value, .025), sim_hi = stats::quantile(value, .975)), by = decile], obs_dec, by = "decile")
  d[, inside := observed >= sim_lo - 1e-9 & observed <= sim_hi + 1e-9]
  a <- data.table::data.table(decile = "at_risk_prediabetes", sim_lo = stats::quantile(sim_ar, .025),
                              sim_hi = stats::quantile(sim_ar, .975), observed = obs_ar)
  a[, inside := observed >= sim_lo & observed <= sim_hi]
  rbind(d, a)
}
