# No-true-change null models. General: works on the standard long table
# (id, cluster, arm, visit, test, value, on_med, stage) and a design list
# supplied by the dataset (see datasets/<name>/eligibility.R).
#
# Approach
# 1. Per test, fit value ~ factor(visit) + (1 | cluster/id) with nlme::lme.
#    Null A: independent residuals. Null B: corAR1 within person.
#    Medicated person-visits are excluded (treated values are not natural variability).
#    This gives, per test, SDs of cluster, person and residual effects, and phi.
# 2. Between-test correlations, by method of moments on visit-centred values
#    r = value - mean(value | test, visit). For tests a, b and visit lag L:
#      C_L = average cov(r_a at visit s, r_b at visit t) over |s - t| = L.
#    Model: C_L = P_ab + R_ab * g_L, with g_0 = 1 and g_L = (phi_a phi_b)^(L/2)
#    (g_L = 0 for L > 0 under Null A). P_ab = covariance of the stable
#    (cluster + person) levels, R_ab = same-visit residual covariance.
#    Solved by least squares over L = 0, 1, 2. Converted to correlations with
#    the model SDs; the same stable-level correlation is used for the cluster
#    and the person component.
# 3. Simulation: each person has a fixed true level (cluster + person effect)
#    plus visit-specific population means mu[test, visit] (drift) plus
#    residual noise drawn jointly over 3 tests x 3 visits. No individual change.
#    mu is calibrated so the simulated enrolled sample reproduces the observed
#    mean at every test x visit after selection, dropout and design rules,
#    because selection on baseline values shifts the enrolled means.
# 4. Optional (primary specification): glucose tests are modelled on the
#    natural-log scale (log-normal values), and one scale factor multiplies the
#    between-person SD of the log-glucose tests in the screening population,
#    calibrated so the simulated share excluded at the baseline test matches the
#    trial's figure. The enrolled sample is selected, so its spread understates
#    the screening population's; this corrects that with a single parameter.

#' Put values on the model scale (natural log for the listed tests).
#' @param dt Long table. @param log_tests Tests modelled on the log scale.
to_model_scale <- function(dt, log_tests) {
  dt <- data.table::copy(dt)
  dt[test %in% log_tests, value := log(value)]
  dt[]
}

#' Sample skewness.
#' @param x Numeric vector (NA removed).
skewness <- function(x) { x <- x[!is.na(x)]; mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5 }

#' Fit one null model for one test.
#' @param d Long rows for one test (medicated rows already removed).
#' @param type "A" (independent) or "B" (AR(1)). @return list of parameters and fit status.
fit_null <- function(d, type) {
  d <- d[!is.na(value)]
  d[, `:=`(vf = factor(visit), vi = match(visit, sort(unique(visit))))]
  cor <- if (type == "B") nlme::corAR1(form = ~ vi | cluster / id) else NULL
  fit1 <- function(opt) tryCatch(
    nlme::lme(value ~ vf, random = ~ 1 | cluster / id, data = d, correlation = cor,
              method = "REML", control = nlme::lmeControl(opt = opt, returnObject = FALSE)),
    error = function(e) e)
  m <- fit1("nlminb"); optimiser <- "nlminb"
  if (inherits(m, "error")) { m <- fit1("optim"); optimiser <- "optim" }
  if (inherits(m, "error")) return(list(ok = FALSE, error = conditionMessage(m), type = type))
  vc <- nlme::VarCorr(m)
  sds <- suppressWarnings(as.numeric(vc[, "StdDev"]))
  phi <- if (type == "B") unname(coef(m$modelStruct$corStruct, unconstrained = FALSE)) else 0
  list(ok = TRUE, type = type, optimiser = optimiser, n_obs = nrow(d), n_people = data.table::uniqueN(d$id),
       fixef = nlme::fixef(m), sd_cluster = sds[2], sd_person = sds[4], sd_resid = m$sigma,
       phi = phi, logLik = as.numeric(logLik(m)), AIC = AIC(m))
}

#' Between-test moment covariances C_L for every test pair.
#' @param dt Long table (medicated rows removed). @param visits Visit values.
#' @return data.table test_a, test_b, lag, cov.
cross_moments <- function(dt, visits) {
  d <- dt[!is.na(value)][, r := value - mean(value), by = .(test, visit)]
  w <- data.table::dcast(d, id ~ test + visit, value.var = "r")
  tests <- levels(dt$test)
  out <- list()
  for (a in tests) for (b in tests) if (match(a, tests) < match(b, tests))
    for (s in seq_along(visits)) for (t in seq_along(visits)) {
      x <- w[[paste(a, visits[s], sep = "_")]]; y <- w[[paste(b, visits[t], sep = "_")]]
      out[[length(out) + 1]] <- data.table::data.table(test_a = a, test_b = b, lag = abs(s - t),
                                                       cov = stats::cov(x, y, use = "complete.obs"))
    }
  data.table::rbindlist(out)[, .(cov = mean(cov)), by = .(test_a, test_b, lag)]
}

#' Turn fits + moments into simulation parameters for one null.
#' @param fits Named list (by test) of fit_null results. @param mom cross_moments output.
#' @return list(tests, sd_c, sd_p, sd_e, phi, cor_level, cor_resid, mu).
null_params <- function(fits, mom) {
  tests <- names(fits)
  g <- function(...) sapply(fits, `[[`, ...)
  p <- list(tests = tests, sd_c = g("sd_cluster"), sd_p = g("sd_person"), sd_e = g("sd_resid"),
            phi = g("phi"), log_tests = character(0))
  p$sd_scale <- stats::setNames(rep(1, length(tests)), tests)
  k <- length(tests)
  cl <- cr <- diag(k); dimnames(cl) <- dimnames(cr) <- list(tests, tests)
  est <- list()
  for (i in seq_len(nrow(unique(mom[, .(test_a, test_b)])))) {
    pr <- unique(mom[, .(test_a, test_b)])[i]; a <- pr$test_a; b <- pr$test_b
    m <- mom[test_a == a & test_b == b][order(lag)]
    gl <- ifelse(m$lag == 0, 1, (p$phi[[a]] * p$phi[[b]])^(m$lag / 2))
    co <- stats::coef(stats::lm(m$cov ~ gl))   # cov = P + R * g
    P <- co[[1]]; R <- if (is.na(co[[2]])) m$cov[m$lag == 0] - P else co[[2]]
    tot <- function(x) sqrt(p$sd_c[[x]]^2 + p$sd_p[[x]]^2)
    cl[a, b] <- cl[b, a] <- max(-0.99, min(0.99, P / (tot(a) * tot(b))))
    cr[a, b] <- cr[b, a] <- max(-0.99, min(0.99, R / (p$sd_e[[a]] * p$sd_e[[b]])))
    est[[i]] <- data.table::data.table(test_a = a, test_b = b, cov_level = P, cov_resid = R,
                                       cor_level = cl[a, b], cor_resid = cr[a, b])
  }
  p$cor_level <- cl; p$cor_resid <- cr; p$cross <- data.table::rbindlist(est)
  p
}

#' Residual covariance over tests x visits (test varies fastest).
#' @param p null_params list (optional sd_e_visit). @param n_vis Number of visits.
resid_cov <- function(p, n_vis) {
  k <- length(p$tests); S <- matrix(0, k * n_vis, k * n_vis)
  # optional p$sd_e_visit (tests x visits): residual SD that differs by visit (e.g. lab CV per wave)
  sde <- function(a, v) if (is.null(p$sd_e_visit)) p$sd_e[a] else p$sd_e_visit[a, v]
  for (s in 1:n_vis) for (t in 1:n_vis) for (a in 1:k) for (b in 1:k)
    S[(s - 1) * k + a, (t - 1) * k + b] <- p$cor_resid[a, b] * sde(a, s) * sde(b, t) *
      (p$phi[a] * p$phi[b])^(abs(s - t) / 2)
  make_pd(S)
}

#' Nearest positive-definite matrix when needed.
#' @param S Symmetric matrix.
make_pd <- function(S) {
  if (min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) > 1e-8) return(S)
  as.matrix(Matrix::nearPD(S)$mat)
}

#' Simulate one trial under a null.
#' Screening population per cluster -> screening pass (rate) -> baseline
#' exclusion (design$exclude) -> sample the trial's cluster sizes -> round,
#' stage -> dropout resampled from donors (design$dropout) -> design rules
#' (design$post, e.g. missing by design).
#' @param p null_params with mu (matrix tests x visits). @param design Dataset design list.
#' @param staging cfg$staging. @return list(long, screen) for one simulated trial.
simulate_trial <- function(p, design, staging) {
  tests <- p$tests; k <- length(tests); vis <- design$visits; nv <- length(vis)
  cl <- design$clusters
  Sl_c <- make_pd(p$cor_level * outer(p$sd_c, p$sd_c))
  sdp <- p$sd_p * p$sd_scale
  Sl_p <- make_pd(p$cor_level * outer(sdp, sdp))
  Se <- resid_cov(p, nv)
  N <- ceiling(cl$n * design$oversample)
  u <- MASS::mvrnorm(nrow(cl), rep(0, k), Sl_c)
  tot <- sum(N)
  lev <- MASS::mvrnorm(tot, rep(0, k), Sl_p) + u[rep(seq_len(nrow(cl)), N), , drop = FALSE]
  # optional p$level_mix (test -> fit_level_mixture): Gaussian copula, the level keeps its
  # normal score (cluster correlation, ranks) and takes the mixture as its marginal
  for (t in names(p$level_mix)) { j <- match(t, tests)
    lev[, j] <- level_mixture_quantile(p$level_mix[[t]], stats::pnorm(lev[, j] / sqrt(Sl_c[j, j] + Sl_p[j, j]))) }
  e <- MASS::mvrnorm(tot, rep(0, k * nv), Se)
  Y <- e + lev[, rep(1:k, nv)] + matrix(rep(as.vector(p$mu), each = tot), tot)  # mu tests fastest
  for (j in 1:(k * nv)) {
    tj <- tests[(j - 1) %% k + 1]
    if (tj %in% p$log_tests) Y[, j] <- exp(Y[, j])
    Y[, j] <- round(Y[, j], staging[[tj]]$digits)
  }
  colnames(Y) <- paste(rep(tests, nv), rep(vis, each = k), sep = "_")
  cidx <- rep(seq_len(nrow(cl)), N)
  pass <- stats::runif(tot) < design$pass_rate
  base <- as.data.frame(Y[, paste(tests, vis[1], sep = "_")]); names(base) <- tests
  elig <- pass & !design$exclude(base)
  keep <- unlist(lapply(seq_len(nrow(cl)), function(i) {
    pool <- which(cidx == i & elig)
    if (length(pool) < cl$n[i]) stop("oversample too small for cluster ", cl$cluster[i])
    pool[sample.int(length(pool), cl$n[i])]
  }))
  screen <- c(screened = tot, passed = sum(pass), excluded = sum(pass & !elig), enrolled = length(keep))
  Yk <- Y[keep, , drop = FALSE]
  long <- data.table::data.table(id = rep(seq_along(keep), k * nv), cluster = cl$cluster[cidx[keep]],
                                 arm = cl$arm[cidx[keep]],
                                 visit = rep(rep(vis, each = k), each = length(keep)),
                                 test = factor(rep(rep(tests, nv), each = length(keep)), levels = tests),
                                 value = as.vector(Yk), on_med = FALSE)
  long <- add_stage(long, staging)
  long <- design$dropout(long)
  long <- design$post(long)
  list(long = long, screen = screen)
}

#' Calibrate mu so simulated enrolled means match observed means per test x visit.
#' @param p null_params. @param design Design list. @param staging cfg$staging.
#' @param target Matrix tests x visits of observed means. @param n_rep Trials per step.
#' @param iters Iterations. @return p with mu set.
calibrate_mu <- function(p, design, staging, target, n_rep = 20, iters = 6) {
  p$mu <- target
  for (it in seq_len(iters)) {
    sims <- data.table::rbindlist(lapply(seq_len(n_rep), function(i) simulate_trial(p, design, staging)$long))
    m <- to_model_scale(sims, p$log_tests)[!is.na(value), mean(value), by = .(test, visit)]
    cur <- target; cur[cbind(as.character(m$test), as.character(m$visit))] <- m$V1
    p$mu <- p$mu + (target - cur)
  }
  p$calib_gap <- target - cur
  p
}

#' Calibrate the between-person SD scale factor of the given tests so the
#' simulated share excluded at the baseline test matches a target. Bisection;
#' mu is re-calibrated at every step. This is the only calibration target.
#' @param p null_params. @param design Design list. @param staging cfg$staging.
#' @param target Observed means (model scale). @param tests Tests whose sd_p is scaled.
#' @param target_excl Target excluded share among screen-passers. @param lo,hi Search range.
#' @param steps Bisection steps. @param n_rep,iters Mean calibration settings.
calibrate_scale <- function(p, design, staging, target, tests, target_excl, lo, hi, steps, n_rep, iters) {
  excl_share <- function(f) {
    q <- p; q$sd_scale[tests] <- f
    q <- calibrate_mu(q, design, staging, target, n_rep, iters)
    sc <- rowSums(sapply(seq_len(n_rep), function(i) simulate_trial(q, design, staging)$screen))
    list(p = q, share = sc[["excluded"]] / sc[["passed"]])
  }
  for (s in seq_len(steps)) {
    mid <- (lo + hi) / 2; r <- excl_share(mid)
    if (r$share < target_excl) lo <- mid else hi <- mid
  }
  r <- excl_share((lo + hi) / 2)
  r$p$excl_share_calibrated <- r$share
  r$p
}

#' Null C parameters: start from a fitted null, fix the within-person residual SD
#' at published short-term variability, set between-person SD so that the
#' observed baseline variance is preserved (between = total - cluster - within),
#' and drop AR(1). Cross-test correlations are kept from the base null.
#' @param base null_params of the base null. @param cv Named list test -> list(cvi, cva) or list(total_cv).
#' @param base_var Named observed baseline variance per test (model scale).
#' @param base_mean Named observed baseline mean per test (original scale).
#' @return null_params; stops if any between-person variance is not positive.
null_params_published <- function(base, cv, base_var, base_mean) {
  p <- base
  tot <- sapply(cv, function(x) if (!is.null(x$total_cv)) x$total_cv else sqrt(x$cvi^2 + x$cva^2))
  for (t in names(tot)) {
    p$sd_e[[t]] <- if (t %in% p$log_tests) sqrt(log(1 + tot[[t]]^2)) else tot[[t]] * base_mean[[t]]
    b <- base_var[[t]] - p$sd_c[[t]]^2 - p$sd_e[[t]]^2
    if (!is.finite(b) || b <= 0) stop("Null C: non-positive between-person variance for ", t, " (", signif(b, 3), ")")
    p$sd_p[[t]] <- sqrt(b)
  }
  p$phi[] <- 0
  p$total_cv <- tot
  p$sd_scale[] <- 1
  p
}

#' Within-person variance across visits after removing visit means (drift),
#' averaged over people with every visit (model scale).
#' @param dt Long table (one test, medicated rows removed). @return numeric.
within_person_variance <- function(dt) {
  d <- dt[!is.na(value)][, r := value - mean(value), by = visit]
  d[, k := .N, by = id]
  d[k == max(k), stats::var(r), by = id][, mean(V1)]
}

#' Observed baseline variance (model scale) and mean (original scale) per test,
#' the inputs of null_params_published.
#' @param fitdat Long table, medicated rows removed. @param log_tests Log-scale tests. @param base Baseline visit.
baseline_moments <- function(fitdat, log_tests, base) {
  fd <- to_model_scale(fitdat, log_tests)
  list(var = fd[visit == base & !is.na(value), stats::var(value), by = test][, stats::setNames(V1, test)],
       mean = fitdat[visit == base & !is.na(value), mean(value), by = test][, stats::setNames(V1, test)])
}

#' Deconvolution fit of a k-component normal mixture for the between-person level:
#' observed y = level + e, e ~ N(0, s_w^2). EM on y with every component variance
#' >= s_w^2 (plus a small floor); level components are N(mean_k, var_k - s_w^2).
#' @param y Observed values (model scale). @param s_w Within-person SD to remove.
#' @param k Components. @param iters EM iterations. @return list(pi, mean, sd, sd_obs, loglik, bic, k, n).
fit_level_mixture <- function(y, s_w, k = 2, iters = 2000, tol = 1e-10) {
  y <- y[is.finite(y)]; n <- length(y); fl <- s_w^2 + 1e-6
  q <- stats::quantile(y, (seq_len(k) - 0.5) / k)
  pi <- rep(1 / k, k); mu <- unname(q); v <- rep(max(stats::var(y), fl), k); ll0 <- -Inf
  for (it in seq_len(iters)) {
    d <- sapply(seq_len(k), function(j) pi[j] * stats::dnorm(y, mu[j], sqrt(v[j])))
    tot <- rowSums(d); ll <- sum(log(tot)); r <- d / tot
    nk <- colSums(r); pi <- nk / n; mu <- colSums(r * y) / nk
    v <- pmax(colSums(r * outer(y, mu, "-")^2) / nk, fl)
    if (abs(ll - ll0) < tol * abs(ll)) break; ll0 <- ll
  }
  o <- order(mu)
  list(k = k, n = n, pi = pi[o], mean = mu[o], sd_obs = sqrt(v[o]), sd = sqrt(pmax(v[o] - s_w^2, 0)),
       loglik = ll, bic = -2 * ll + (3 * k - 1) * log(n), iterations = it)
}

#' Quantile function of a (level) normal mixture, centred to mean 0, by grid inversion.
#' @param mix fit_level_mixture output. @param u Probabilities.
level_mixture_quantile <- function(mix, u) {
  m <- mix$mean - sum(mix$pi * mix$mean); s <- pmax(mix$sd, 1e-8)
  g <- seq(min(m - 8 * s), max(m + 8 * s), length.out = 20001)
  cdf <- rowSums(sapply(seq_along(m), function(j) mix$pi[j] * stats::pnorm(g, m[j], s[j])))
  stats::approx(cdf, g, xout = u, ties = "ordered", rule = 2)$y
}
