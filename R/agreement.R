# Agreement between tests on stage. General: standard long table only.

#' Unweighted Cohen's kappa for two categorical vectors (complete pairs only).
#' @param a,b Factors with the same levels. @return kappa.
cohen_kappa <- function(a, b) {
  ok <- !is.na(a) & !is.na(b)
  t <- table(a[ok], b[ok])
  po <- sum(diag(t)) / sum(t)
  pe <- sum(rowSums(t) * colSums(t)) / sum(t)^2
  (po - pe) / (1 - pe)
}

#' Kappa for every test pair at every visit.
#' @param dt Long table. @return visit, test_a, test_b, n, kappa.
kappa_table <- function(dt) {
  w <- data.table::dcast(dt, id + visit ~ test, value.var = "stage")
  tests <- levels(dt$test)
  prs <- utils::combn(tests, 2, simplify = FALSE)
  data.table::rbindlist(lapply(prs, function(p)
    w[, .(test_a = p[1], test_b = p[2], n = sum(!is.na(get(p[1])) & !is.na(get(p[2]))),
          kappa = cohen_kappa(get(p[1]), get(p[2]))), by = visit]))
}

#' Prediabetes overlap among people with every test staged at a visit
#' (UpSet-style: exclusive combinations).
#' @param dt Long table. @return visit, combination, n.
prediabetes_overlap <- function(dt) {
  w <- data.table::dcast(dt, id + visit ~ test, value.var = "stage")
  tests <- levels(dt$test)
  w <- w[stats::complete.cases(w[, ..tests])]
  w[, combination := apply(sapply(tests, function(t) ifelse(get(t) == "prediabetes", t, NA)), 1,
                           function(r) if (all(is.na(r))) "none" else paste(stats::na.omit(r), collapse = "&"))]
  w[, .(n = .N), by = .(visit, combination)][, n_complete := sum(n), by = visit][order(visit, -n)]
}

#' Among reverters on one test (prediabetes -> normal), share also normal on another
#' test at the later visit.
#' @param dt Long table. @param from,to Visits. @param test_a Reverting test. @param test_b Comparison test.
reverter_agreement <- function(dt, from, to, test_a, test_b) {
  p <- stage_pairs(dt[test == test_a], from, to)[from == "prediabetes" & to == "normal"]
  b <- dt[test == test_b & visit == to & !is.na(stage), .(id, stage_b = stage)]
  m <- merge(p, b, by = "id")
  data.table::data.table(from = from, to = to, test_a = test_a, test_b = test_b,
                         n_reverters = nrow(p), n_with_b = nrow(m),
                         n_also_normal = sum(m$stage_b == "normal"),
                         pct = 100 * mean(m$stage_b == "normal"))
}
