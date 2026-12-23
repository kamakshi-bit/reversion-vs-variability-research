# K-DPP specific design rules and flags.

#' Add K-DPP person-level flags to the long table.
#' mbd_group: diabetes at the 12-month OGTT (FPG or 2hPG, staged on values);
#'   these people had no OGTT at 24 months, so their 24m 2hPG is missing by design.
#' missing_by_design: TRUE on the 24m 2hPG row of an mbd_group person.
#' lost_to_followup: a follow-up value missing for any reason other than design.
#' referred: diagnosed by glucose at 12m and referred for treatment (= mbd_group);
#'   only their transitions out of diabetes are treatment-affected.
#' base_hba1c_diab: baseline HbA1c >= diabetes cut-point.
#' @param dt Staged long table. @return dt with flag columns.
kdpp_add_flags <- function(dt) {
  mbd <- dt[visit == 12 & test %in% c("fpg", "ohpg") & !on_med & stage == "diabetes", unique(id)]
  bh  <- dt[visit == 0 & test == "hba1c" & stage == "diabetes", unique(id)]
  dt[, `:=`(mbd_group = id %in% mbd, referred = id %in% mbd, base_hba1c_diab = id %in% bh)]
  dt[, missing_by_design := mbd_group & visit == 24 & test == "ohpg"]
  dt[, lost_to_followup := visit > 0 & is.na(value) & !missing_by_design]
  dt[]
}

#' Apply the K-DPP missing-by-design rule to a (simulated) staged long table:
#' no 24m OGTT after a 12m glucose diagnosis.
#' @param dt Staged long table. @return dt with flags and blanked 24m 2hPG.
kdpp_post <- function(dt) {
  dt <- kdpp_add_flags(dt)
  dt[missing_by_design == TRUE, `:=`(value = NA_real_, stage = NA)]
  dt[]
}

#' Whole-person dropout donors from the observed data: each person's arm,
#' baseline FPG stage, and loss-to-follow-up indicator for every test x
#' follow-up visit. For the missing-by-design group the 24m 2hPG loss is
#' unobservable and is set to their 24m FPG loss (whole-visit loss).
#' @param long Observed long table with flags. @param visits Visit values.
kdpp_dropout_donors <- function(long, visits) {
  b <- long[visit == visits[1] & test == "fpg", .(id, arm, base_stage = stage)]
  f <- data.table::dcast(long[visit != visits[1]], id ~ test + visit, value.var = "lost_to_followup")
  d <- merge(b, f, by = "id")
  last <- visits[length(visits)]
  mbd <- long[mbd_group == TRUE, unique(id)]
  d[id %in% mbd, (paste0("ohpg_", last)) := get(paste0("fpg_", last))]
  d[]
}

#' Resample observed whole-person loss-to-follow-up patterns onto a simulated
#' trial, within strata of arm x baseline FPG stage.
#' @param sim Simulated staged long table. @param donors kdpp_dropout_donors output.
#' @param visits Visit values.
kdpp_apply_dropout <- function(sim, donors, visits) {
  cols <- setdiff(names(donors), c("id", "arm", "base_stage"))
  b <- sim[visit == visits[1] & test == "fpg", .(id, arm, base_stage = stage)]
  draws <- b[, {
    n <- .N   # stratum size; inside pool[...] .N would be the pool's row count
    pool <- donors[donors$arm == .BY$arm & donors$base_stage %in% .BY$base_stage]
    if (nrow(pool) == 0) pool <- donors[donors$arm == .BY$arm]
    cbind(data.table::data.table(sid = id), pool[sample.int(nrow(pool), n, replace = TRUE), cols, with = FALSE])
  }, by = .(arm, base_stage)]
  lost <- data.table::melt(draws[, c("sid", cols), with = FALSE], id.vars = "sid")[value == TRUE]
  lost[, c("test", "visit") := data.table::tstrsplit(as.character(variable), "_")]
  lost[, visit := as.numeric(visit)]
  sim[lost, on = .(id = sid, test, visit), `:=`(value = NA_real_, stage = NA)]
  sim[]
}

#' K-DPP trial design for simulating the null: real cluster sizes and arms,
#' IDRS pass rate, baseline OGTT exclusion, dropout and missing by design.
#' @param long Observed long table. @param cfg Config list.
kdpp_design <- function(long, cfg) {
  visits <- unlist(cfg$visits); tr <- cfg$trial
  donors <- kdpp_dropout_donors(long, visits)
  list(
    visits = visits,
    clusters = long[visit == visits[1] & test == "fpg", .(n = .N), by = .(cluster, arm)][order(cluster)],
    pass_rate = tr$idrs_pass_rate,
    # screening population large enough after IDRS and OGTT exclusion, with margin
    oversample = cfg$sim_oversample / (tr$idrs_pass_rate * tr$n_enrolled / tr$n_ogtt),
    exclude = function(base) base$fpg >= tr$exclusion_fpg | base$ohpg >= tr$exclusion_ohpg,
    dropout = function(sim) kdpp_apply_dropout(sim, donors, visits),
    post = kdpp_post)
}
