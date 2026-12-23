# CHARLS specific: attrition, missingness donors and the design list used by
# simulate_trial (R/null_models.R). No screening, no exclusion, no arms: the
# simulated population is the eligible people without diabetes history at 2011,
# in their observed numbers per community.

#' Attrition table, per test: sampled -> age -> blood drawn -> valid -> in 2015 -> blood 2015 -> valid 2015.
#' @param d charls_read output. @param cfg Config list.
charls_attrition <- function(d, cfg) {
  c2 <- cfg$charls; out <- list()
  for (t in c("fpg", "hba1c")) {
    x <- data.table::copy(d)
    if (t == "fpg") x[, `:=`(v11 = !is.na(charls_fpg_valid(glu11, fast11_code == 1, c2$fpg_min)),
                             v15 = !is.na(charls_fpg_valid(glu15, fast15_code == 1, c2$fpg_min)))]
    else x[, `:=`(v11 = !is.na(a1c11), v15 = !is.na(a1c15))]
    s <- list(
      "1 wave-1 respondents" = x[r1iwstat == 1],
      "2 aged >= 45 at 2011" = x[r1iwstat == 1 & age >= c2$min_age],
      "3 blood drawn 2011" = x[r1iwstat == 1 & age >= c2$min_age & blood11],
      "4 valid test 2011" = x[r1iwstat == 1 & age >= c2$min_age & blood11 & v11])
    e <- s[[4]]
    s[["5 interviewed 2015"]] <- e[iwstat15 == 1]
    s[["6 blood drawn 2015"]] <- e[iwstat15 == 1 & blood15]
    s[["7 valid test 2015"]] <- e[iwstat15 == 1 & blood15 & v15]
    tab <- data.table::data.table(test = t, step = names(s), n = vapply(s, nrow, 1L))
    tab[, pct_of_previous := round(100 * n / data.table::shift(n), 1)]
    dd <- e[, .N, by = .(iwstat15)][order(iwstat15)]
    dd[, `:=`(test = t, status = c(`1` = "interviewed", `4` = "not interviewed, alive", `5` = "died 2013-2015",
                                   `6` = "died before 2013", `9` = "alive or dead unknown")[as.character(iwstat15)])]
    out[[t]] <- list(steps = tab, status_2015 = dd)
  }
  list(steps = data.table::rbindlist(lapply(out, `[[`, "steps")),
       status_2015 = data.table::rbindlist(lapply(out, `[[`, "status_2015")))
}

#' Whole-person missingness donors: baseline stage and whether the 2015 value is missing,
#' among eligible people without diabetes history at 2011.
#' @param long charls_long output. @param visits Visit values.
charls_donors <- function(long, visits) {
  b <- long[visit == visits[1] & !hist11, .(id, base_stage = stage)]
  f <- long[visit == visits[2], .(id, lost = is.na(value))]
  merge(b, f, by = "id")
}

#' Resample donors' missingness onto a simulated table within baseline stage.
#' @param sim Simulated staged long table. @param donors charls_donors output. @param visits Visits.
charls_apply_dropout <- function(sim, donors, visits) {
  b <- sim[visit == visits[1], .(id, base_stage = stage)]
  b[, lost := {
    pool <- donors$lost[donors$base_stage %in% .BY$base_stage]
    if (!length(pool)) pool <- donors$lost
    pool[sample.int(length(pool), .N, replace = TRUE)]
  }, by = base_stage]
  sim[visit == visits[2] & id %in% b[lost == TRUE, id], `:=`(value = NA_real_, stage = NA)]
  sim[]
}

#' Design list for simulate_trial.
#' @param long charls_long output (FPG). @param cfg Config list. @param fpg_min Plausibility minimum.
charls_design <- function(long, cfg, fpg_min = cfg$charls$fpg_min) {
  visits <- unlist(cfg$charls$visits)
  donors <- charls_donors(long, visits)
  list(visits = visits,
       clusters = long[visit == visits[1] & !hist11, .(n = .N), by = .(cluster, arm)][order(cluster)],
       pass_rate = 1, oversample = 1,
       exclude = function(base) rep(FALSE, nrow(base)),
       dropout = function(sim) charls_apply_dropout(sim, donors, visits),
       post = function(sim) {        # the plausibility rule applies to simulated values too
         sim[!is.na(value) & value < fpg_min, `:=`(value = NA_real_, stage = NA)]
         sim[, missing_by_design := FALSE][]
       })
}
