# Sensitivity variants. Each takes a staged standard long table and returns a
# modified copy; the same function is applied to observed and simulated data.

#' Blank a value and its stage.
#' @param dt Long table. @param rows Logical row selector.
blank <- function(dt, rows) { dt[rows, `:=`(value = NA_real_, stage = NA)]; dt[] }

#' (a) Drop implausible low values of one test.
#' @param dt Long table. @param test_name Test. @param min_value Lowest plausible value.
drop_low_values <- function(dt, test_name, min_value) {
  dt <- data.table::copy(dt); blank(dt, dt$test == test_name & !is.na(dt$value) & dt$value < min_value)
}

#' (a2) Drop a whole multi-test visit (e.g. the OGTT: fasting and 2-hour values)
#' when one test is below a plausibility limit.
#' @param dt Long table. @param test_name Trigger test. @param min_value Limit.
#' @param tests_dropped Tests dropped at that person-visit.
drop_visit_if_low <- function(dt, test_name, min_value, tests_dropped) {
  dt <- data.table::copy(dt)
  bad <- dt[test == test_name & !is.na(value) & value < min_value, .(id, visit)]
  blank(dt, paste(dt$id, dt$visit) %in% paste(bad$id, bad$visit) & dt$test %in% tests_dropped)
}

#' (b) Re-stage with different cut-points (medication rule as in the primary analysis).
#' @param dt Long table. @param staging Full staging list with changed cut-points.
restage <- function(dt, staging) add_stage(data.table::copy(dt), staging)

#' (c) Drop values within a tolerance of either cut-point of their test.
#' @param dt Long table. @param staging cfg$staging. @param tol Named list test -> tolerance.
drop_near_cut <- function(dt, staging, tol) {
  dt <- data.table::copy(dt)
  near <- rep(FALSE, nrow(dt))
  for (t in names(tol)) {
    x <- round(dt$value, staging[[t]]$digits)
    near <- near | (dt$test == t & !is.na(x) &
                    (abs(x - staging[[t]]$lower) <= tol[[t]] + 1e-9 | abs(x - staging[[t]]$upper) <= tol[[t]] + 1e-9))
  }
  blank(dt, near)
}

#' (d) Combined stage across tests (the worse stage; NA unless all are staged),
#' added as a new test.
#' @param dt Long table. @param tests Tests to combine. @param name New test name.
combined_stage <- function(dt, tests, name) {
  w <- data.table::dcast(dt[test %in% tests], id + cluster + arm + visit ~ test, value.var = "stage")
  s <- do.call(pmax, lapply(tests, function(t) as.integer(w[[t]])))
  out <- w[, .(id, cluster, arm, visit, test = factor(name), value = NA_real_,
               stage = factor(STAGES[s], levels = STAGES))]
  out[]
}

#' (e) Drop people flagged in a column from one test.
#' @param dt Long table. @param test_name Test. @param flag Logical person-level column name.
drop_flagged <- function(dt, test_name, flag) {
  dt <- data.table::copy(dt); dt[!(test == test_name & get(flag) == TRUE)]
}

#' Inverse-probability-of-attrition weights. For each test and follow-up visit,
#' P(observed at this and every earlier follow-up visit | covariates) by logistic
#' regression; observed rows get weight 1/P, baseline rows 1.
#' @param dt Long table. @param cov Person-level covariates (id + columns).
#' @param formula_rhs Right-hand side, may use base_stage (baseline stage of that test).
ipaw_weights <- function(dt, cov, formula_rhs) {
  dt <- data.table::copy(dt); dt[, w := 1]
  vis <- sort(unique(dt$visit))
  for (t in unique(dt$test)) {
    b <- merge(dt[test == t & visit == vis[1] & !is.na(stage), .(id, base_stage = stage)], cov, by = "id")
    seen <- rep(TRUE, nrow(b))
    for (v in vis[-1]) {
      o <- dt[test == t & visit == v, .(id, obs = !is.na(stage))]
      seen <- seen & (o$obs[match(b$id, o$id)] %in% TRUE)
      m <- stats::glm(stats::as.formula(paste("seen ~", formula_rhs)), family = stats::binomial(),
                      data = cbind(b, seen = seen))
      pr <- stats::predict(m, newdata = b, type = "response")
      dt[test == t & visit == v, w := 1 / pr[match(id, b$id)]]
    }
  }
  dt[is.na(w), w := 1][]
}

#' Sensitivity variants (a)-(e) as functions of a staged long table, built from
#' cfg$sensitivity. (f) re-weights observed data only and is handled separately.
#' Each returns list(data, visits) where visits are the visits for transitions.
#' @param cfg Config list.
sensitivity_variants <- function(cfg) {
  s <- cfg$sensitivity; st <- cfg$staging; v <- unlist(cfg$visits)
  who <- st; who$fpg$lower <- s$b_who_fpg_lower
  list(
    a_ohpg_min = function(d) list(data = drop_low_values(d, "ohpg", s$a_ohpg_min), visits = v),
    a2_ohpg_min_drop_ogtt = function(d) list(data = drop_visit_if_low(d, "ohpg", s$a_ohpg_min,
                                              unlist(s$a2_ohpg_min_drop_ogtt)), visits = v),
    b_who_fpg  = function(d) list(data = restage(d, who), visits = v),
    c_near_cut = function(d) list(data = drop_near_cut(d, st, s$c_near_cut), visits = v),
    d_fpg_hba1c_0_24 = function(d) list(data = combined_stage(d, unlist(s$d_combined_tests), "fpg_hba1c"),
                                        visits = v[c(1, length(v))]),
    e_drop_base_hba1c_diab = function(d) list(data = drop_flagged(d, "hba1c", s$e_flag), visits = v))
}
