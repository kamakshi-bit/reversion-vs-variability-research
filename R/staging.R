STAGES <- c("normal", "prediabetes", "diabetes")

#' Stage values against two cut-points after rounding.
#' @param x Numeric values. @param cut list(lower, upper, digits).
#' @return Factor with levels normal/prediabetes/diabetes (NA stays NA).
stage_value <- function(x, cut) {
  x <- round(x, cut$digits) # float32 storage: 5.6999998 must stage as 5.7
  factor(ifelse(x < cut$lower, 1L, ifelse(x < cut$upper, 2L, 3L)),
         levels = 1:3, labels = STAGES)
}

#' Add a stage column to a standard long table.
#' Expects columns test, value and (optionally) on_med. A person on diabetes
#' medication at a visit is staged diabetes for every test MEASURED at that
#' visit; a test that was not done is never staged.
#'
#' Validation (K-DPP, analysis/01): HbA1c stages equal the trial's hba1cada
#' exactly. The trial's glycemiaADA combines FPG and 2hPG into one code, so our
#' two stages are combined the same way before comparing: diabetes if either is
#' diabetes; IGT if 2hPG prediabetes; IFG if FPG prediabetes and 2hPG normal;
#' NGT if both normal. Compared on values only (trial codes ignore medication):
#' 0 mismatches at every visit.
#' @param dt data.table with test, value, on_med. @param staging cfg$staging.
#' @return dt with stage (by reference and returned).
add_stage <- function(dt, staging) {
  dt[, stage := factor(NA_integer_, levels = 1:3, labels = STAGES)]
  for (t in unique(dt$test)) dt[test == t, stage := stage_value(value, staging[[t]])]
  if (isTRUE(staging$medication_means_diabetes) && "on_med" %in% names(dt))
    dt[on_med %in% TRUE & !is.na(value), stage := factor("diabetes", levels = STAGES)]
  dt[]
}
