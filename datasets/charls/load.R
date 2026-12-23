# CHARLS specific: file reading, wave-1 to wave-3 ID link, the long table.
# Sources and page numbers for every variable are in outputs/logs/decisions.md ("CHARLS").

CHARLS_TESTS <- c(fpg = "glucose (mg/dL)", hba1c = "HbA1c (%)")

#' Wave-3 12-character ID from a wave-1 11-character ID: the 9-digit wave-1
#' household ID + "0" (household-split digit) + the 2-digit person number
#' (Harmonized CHARLS D codebook, printed p.24). Used only to check the
#' Harmonized link; the analysis links through Harmonized ID_w1 -> ID.
#' @param id_w1 Character wave-1 IDs.
charls_id_w3 <- function(id_w1) {
  stopifnot(all(nchar(id_w1) == 11))
  paste0(substr(id_w1, 1, 9), "0", substr(id_w1, 10, 11))
}

#' Valid fasting glucose: self-reported fasting and at least the plausibility minimum.
#' @param glu Glucose (mg/dL). @param fasting Logical. @param min_value Lowest plausible value.
charls_fpg_valid <- function(glu, fasting, min_value) {
  ifelse(fasting %in% TRUE & !is.na(glu) & glu >= min_value, glu, NA_real_)
}

#' Stop if a glucose vector looks like mmol/L rather than mg/dL.
#' @param x Glucose values.
charls_check_mgdl <- function(x) {
  med <- stats::median(x, na.rm = TRUE)
  if (!is.finite(med) || med < 40) stop("glucose median ", med, ": not mg/dL")
  invisible(TRUE)
}

#' Diabetes history at a wave from Harmonized variables: doctor-diagnosed
#' diabetes or any diabetes medication. Special missing codes count as no.
#' @param diabe,rx Harmonized rWdiabe, rWrxdiab_c (numeric; NA for special missing).
charls_history <- function(diabe, rx) (as.numeric(diabe) %in% 1) | (as.numeric(rx) %in% 1)

#' Read the raw files into one person-level table (wide), linked through Harmonized IDs.
#' @param cfg Config list. @return data.table, one row per Harmonized wave-1 respondent.
charls_read <- function(cfg) {
  r <- cfg$charls$raw
  rd <- function(f, ...) data.table::as.data.table(haven::read_dta(file.path(r, f), ...))
  h <- rd("harmonized/H_CHARLS_D_Data.dta",
          col_select = c("ID", "ID_w1", "communityID", "inw1", "r1iwstat", "r3iwstat", "r1agey", "ragender",
                         "r1diabe", "r1rxdiab_c", "r3diabe", "r3rxdiab_c"))
  h <- h[!is.na(ID_w1) & ID_w1 != ""]
  b1 <- rd("2011/Blood_20140429.dta")[, .(ID_w1 = ID, blood11 = TRUE, glu11 = newglu, a1c11 = newhba1c,
                                         fast11_code = qc1_va003, bloodweight)]
  b3 <- rd("2015/Blood.dta")[, .(ID, blood15 = TRUE, glu15 = as.numeric(bl_glu), a1c15 = as.numeric(bl_hbalc),
                                 fast15_code = as.numeric(bl_fasting), Blood_weight)]
  psu <- rd("2011/psu.dta")[, .(communityID, urban = as.numeric(urban_nbs))]
  d <- merge(h, b1, by = "ID_w1", all.x = TRUE)
  d <- merge(d, b3, by = "ID", all.x = TRUE)
  d <- merge(d, psu, by = "communityID", all.x = TRUE)
  d[is.na(blood11), blood11 := FALSE][is.na(blood15), blood15 := FALSE]
  d[, `:=`(age = as.numeric(r1agey), sex = factor(as.numeric(ragender), 1:2, c("man", "woman")),
           iwstat15 = as.numeric(r3iwstat),
           hist11 = charls_history(r1diabe, r1rxdiab_c), hist15 = charls_history(r3diabe, r3rxdiab_c))]
  d[]
}

#' Standard long table for FPG (primary) or HbA1c (descriptives / agreement).
#' Eligible: age >= min_age at 2011 and a valid baseline value of the test.
#' Valid FPG: fasting (code 1) and >= fpg_min. Diabetes history means diabetes for a measured value.
#' @param d charls_read output. @param cfg Config list. @param test "fpg" or "hba1c".
#' @param fpg_min Plausibility minimum for FPG.
charls_long <- function(d, cfg, test = "fpg", fpg_min = cfg$charls$fpg_min) {
  v <- unlist(cfg$charls$visits)
  x <- data.table::copy(d)
  if (test == "fpg") {
    x[, `:=`(y11 = charls_fpg_valid(glu11, fast11_code == 1, fpg_min), y15 = charls_fpg_valid(glu15, fast15_code == 1, fpg_min))]
  } else {
    x[, `:=`(y11 = as.numeric(a1c11), y15 = as.numeric(a1c15))]
  }
  x <- x[age >= cfg$charls$min_age & !is.na(y11)]
  long <- rbind(x[, .(id = ID, cluster = communityID, visit = v[1], value = y11, on_med = hist11)],
                x[, .(id = ID, cluster = communityID, visit = v[2], value = y15, on_med = hist15)])
  long[, `:=`(arm = "overall", test = factor(test), missing_by_design = FALSE)]
  long <- add_stage(long, cfg$staging)
  p <- x[, .(id = ID, hist11, age, sex, urban, bloodweight, iwstat15)]
  merge(long, p, by = "id")[order(id, visit)]
}

#' Add or replace entries under the "charls" key of numbers.json.
#' @param cfg Config list. @param ... Named values (scalars or lists).
record_charls <- function(cfg, ...) {
  f <- cfg$paths$numbers_json
  cur <- if (file.exists(f)) jsonlite::read_json(f) else list()
  ch <- cur$charls %||% list(); new <- list(...); ch[names(new)] <- new
  record_numbers(cfg, charls = ch[order(names(ch))])
}
