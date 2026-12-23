# K-DPP specific loading. Produces the standard long table used by R/.
# Column meanings confirmed from the figshare file (doi 10.6084/m9.figshare.5661610):
#   suffix 0/1/2 = baseline/12m/24m; diabdrugs_1 / diabdrugs_2 = diabetes drugs at
#   12m / 24m (confirmed against the long-format secondary file, timepoint column);
#   diabdrugs_10 / diabdrugs_20 are baseline and entirely empty (no known diabetes).
#   Glucose uses the mg/dL columns, never the mmol/L ones.

KDPP_TEST_COLS <- c(hba1c = "hba1c", fpg = "fpgmgdl", ohpg = "twohrpgmgdl")
KDPP_MED_COLS  <- c(`12` = "diabdrugs_1", `24` = "diabdrugs_2")

#' Read the raw K-DPP wide file (never modified).
#' @param cfg Config list. @return data.table, one row per person.
kdpp_read_wide <- function(cfg) {
  data.table::as.data.table(readxl::read_excel(cfg$paths$raw_kdpp_primary,
                                               skip = cfg$paths$raw_skip_rows))
}

#' Reshape K-DPP wide data to the standard long table.
#' @param w Wide data.table. @param cfg Config list.
#' @return data.table: id, cluster, arm, visit, test, value, on_med.
kdpp_to_long <- function(w, cfg) {
  visits <- unlist(cfg$visits)
  out <- data.table::rbindlist(lapply(seq_along(visits), function(k) {
    v <- visits[k]
    med <- if (as.character(v) %in% names(KDPP_MED_COLS)) w[[KDPP_MED_COLS[[as.character(v)]]]] else NA
    # "Not known" is treated as not on medication (only "Yes" triggers the override).
    on_med <- !is.na(med) & med == "Yes"
    med_unknown <- !is.na(med) & med == "Not known"
    data.table::rbindlist(lapply(names(KDPP_TEST_COLS), function(t)
      data.table::data.table(id = w$participant_id, cluster = as.integer(w$cluster0),
                             arm = tolower(w$arms0), visit = v, test = t,
                             value = as.numeric(w[[paste0(KDPP_TEST_COLS[[t]], k - 1)]]),
                             on_med = on_med, med_unknown = med_unknown)))
  }))
  out[, test := factor(test, levels = unlist(cfg$tests))]
  out[]
}

#' Baseline person-level characteristics for Table 1.
#' @param w Wide data.table. @return data.table, one row per person.
kdpp_baseline <- function(w) {
  w[, .(id = participant_id, cluster = as.integer(cluster0), arm = tolower(arms0),
        age = age0, sex, idrs = idrsscore0, waist = waist0, bmi = bmi0,
        hba1c = round(hba1c0, 1), fpg = fpgmgdl0, ohpg = twohrpgmgdl0)]
}

#' Trial's own stage coding, for the staging check.
#' @param w Wide data.table. @return long data.table id, visit, hba1cada, glycemiaADA.
kdpp_trial_codes <- function(w, cfg) {
  visits <- unlist(cfg$visits)
  data.table::rbindlist(lapply(seq_along(visits), function(k)
    data.table::data.table(id = w$participant_id, visit = visits[k],
                           hba1cada = w[[paste0("hba1cada", k - 1)]],
                           glycemiaADA = w[[paste0("glycemiaADA", k - 1)]])))
}
