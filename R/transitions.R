# General transition counting on the standard long table
# (id, cluster, arm, visit, test, value, stage, ...). Knows nothing about any dataset.

#' Add an "overall" copy of the rows so every summary is per arm and overall.
#' @param dt data.table with an arm column. @return dt with arm = "overall" rows appended.
with_overall <- function(dt) rbind(dt, data.table::copy(dt)[, arm := "overall"])

#' Pair each person's stage at two visits, per test.
#' @param dt Long table. @param from,to Visit values. @param keep Extra columns to carry.
#' @return id, cluster, arm, test, keep..., from, to.
stage_pairs <- function(dt, from, to, keep = NULL) {
  a <- dt[visit == from, c(unique(c("id", "cluster", "arm", "test", keep)), "stage"), with = FALSE]
  data.table::setnames(a, "stage", "from")
  b <- dt[visit == to, c("id", "arm", "test", "stage", if ("w" %in% names(dt)) "w"), with = FALSE]
  data.table::setnames(b, "stage", "to")
  merge(a, b, by = c("id", "arm", "test"))[!is.na(from) & !is.na(to)]
}

#' Full 3x3 transition counts between two visits.
#' Every cell is returned (zeros included) with the row percentage. If the
#' table has a weight column w, counts are sums of the later visit's weights.
#' @param dt Long table. @param from,to Visit values. @param by Grouping columns.
#' @return data.table: by..., from, to, n, row_n, pct.
transition_matrix <- function(dt, from, to, by = c("arm", "test")) {
  p <- stage_pairs(dt, from, to, keep = by)
  grid <- unique(p[, ..by])[, k := 1][data.table::CJ(from = factor(STAGES, STAGES),
                                         to = factor(STAGES, STAGES))[, k := 1],
                                      on = "k", allow.cartesian = TRUE][, k := NULL]
  n <- if ("w" %in% names(p)) p[, .(N = sum(w)), by = c(by, "from", "to")] else p[, .N, by = c(by, "from", "to")]
  out <- merge(grid, n, by = c(by, "from", "to"), all.x = TRUE)
  out[is.na(N), N := 0]
  out[, row_n := sum(N), by = c(by, "from")]
  out[, pct := 100 * N / row_n]
  data.table::setnames(out, "N", "n")[]
}

#' Transition matrices for consecutive visit intervals, labelled "a->b".
#' @param dt Long table. @param visits Visit values in order. @param by Grouping columns.
transition_matrices <- function(dt, visits, by = c("arm", "test")) {
  data.table::rbindlist(lapply(seq_len(length(visits) - 1), function(i)
    transition_matrix(dt, visits[i], visits[i + 1], by)[, interval := paste0(visits[i], "->", visits[i + 1])]))
}

#' Cumulative progression to diabetes from the first to the last visit.
#' Among people not diabetic at the first visit: progressed = diabetic at any
#' later visit; denominator = progressed or with a non-diabetic stage at the last visit.
#' @param dt Long table. @param visits Visit values in order. @param by Grouping columns.
cumulative_progression <- function(dt, visits, by = c("arm", "test")) {
  w <- data.table::dcast(dt, id + arm + test ~ visit, value.var = "stage")
  v <- as.character(visits)
  w <- w[!is.na(get(v[1])) & get(v[1]) != "diabetes"]
  w[, prog := Reduce(`|`, lapply(v[-1], function(x) get(x) %in% "diabetes"))]
  w[, known := prog | !is.na(get(v[length(v)]))]
  w[known == TRUE, .(n_progressed = sum(prog), n = .N, pct = 100 * mean(prog)), by = by]
}

#' Missing follow-up by baseline stage, excluding values missing by design.
#' @param dt Long table with missing_by_design. @param base Baseline visit.
#' @param by Grouping columns. @return counts missing per follow-up visit, with chi-square p
#'   across baseline stages (exploratory).
attrition_table <- function(dt, base, by = c("arm", "test")) {
  b <- dt[visit == base & !is.na(stage), .(id, arm, test, base_stage = stage)]
  f <- merge(dt[visit != base], b, by = c("id", "arm", "test"))
  f <- f[missing_by_design == FALSE]
  tab <- f[, .(n = .N, n_missing = sum(is.na(value)), pct_missing = 100 * mean(is.na(value))),
           by = c(by, "visit", "base_stage")]
  p <- f[, .(p_chisq_by_base_stage = tryCatch(suppressWarnings(
          stats::chisq.test(table(droplevels(base_stage), is.na(value)))$p.value), error = function(e) NA_real_)),
         by = c(by, "visit")]
  merge(tab, p, by = c(by, "visit"))[order(test, arm, visit, base_stage)]
}

#' Reverters' later risk: among people prediabetic at the first visit and not
#' referred (undiagnosed) at the second, compare reverters (normal at visit 2)
#' with stayers (prediabetic at visit 2) for diabetes at visit 3 by the same test.
#' @param dt Long table with a referred column. @param visits Three visit values.
#' @param by Grouping columns. @return counts, risks, risk ratio and risk difference per group.
reverter_risk <- function(dt, visits, by = c("arm", "test")) {
  w <- data.table::dcast(dt, id + arm + test + referred ~ visit, value.var = "stage")
  v <- as.character(visits)
  w <- w[get(v[1]) %in% "prediabetes" & get(v[2]) %in% c("normal", "prediabetes") & !referred & !is.na(get(v[3]))]
  w[, `:=`(group = data.table::fifelse(get(v[2]) == "normal", "rev", "stay"), dm = get(v[3]) == "diabetes")]
  r <- data.table::dcast(w[, .(n = .N, d = sum(dm)), by = c(by, "group")], stats::as.formula(paste(paste(by, collapse = "+"), "~ group")),
                         value.var = c("n", "d"), fill = 0)
  for (cc in c("n_rev", "d_rev", "n_stay", "d_stay")) if (!cc %in% names(r)) r[, (cc) := 0]
  r[, `:=`(risk_rev = d_rev / n_rev, risk_stay = d_stay / n_stay)]
  r[, `:=`(rr = risk_rev / risk_stay, rd = risk_rev - risk_stay)][]
}
