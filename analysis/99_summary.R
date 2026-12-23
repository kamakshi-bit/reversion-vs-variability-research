# outputs/SUMMARY.md: what each output is, every number in numbers.json with its
# source file and key, and what failed or looked wrong.
source("R/utils.R")
cfg <- load_config()
nums <- jsonlite::read_json(cfg$paths$numbers_json)
src <- function(k) {
  rules <- c("^(n_enrolled|n_clusters|n_control|n_intervention|staging_|n_complete|n_base_pre|n_missing|n_base_hba1c|n_visits|n_24m|n_med)" = "analysis/01_load_stage.R",
             "^(obs_|kappa_|cum_prog|basediab_)" = "analysis/02_observed.R -> outputs/tables/transitions_observed.csv, kappa.csv",
             "^sd_scale" = "analysis/03_null_models.R -> outputs/data/null_params.rds",
             "^(exp_|excess_|armdiff_)" = "analysis/05_excess.R -> outputs/tables/primary_outcomes.csv",
             "^validation_" = "analysis/05_excess.R -> outputs/tables/null_validation.csv",
             "^n_cells_" = "analysis/05_excess.R -> outputs/tables/classification_nsub_vs_nfull.csv",
             "^(calibration_|share_within)" = "analysis/06_calibration.R -> outputs/tables/calibration_summary.csv, variance_decomposition.csv",
             "^tipping_" = "analysis/08_tipping_point.R -> outputs/tables/tipping_point.csv",
             "^reverter_" = "analysis/09_reverters.R -> outputs/tables/reverters_later_risk.csv",
             "^hmm_" = "analysis/90_hmm_appendix.R -> outputs/tables/appendix_hmm.md")
  for (r in names(rules)) if (grepl(r, k)) return(rules[[r]])
  "see analysis scripts"
}
val <- function(v) if (is.list(v)) paste(paste0(names(v), "=", unlist(v)), collapse = "; ") else as.character(v)
ch <- nums$charls; nums$charls <- NULL
rows <- vapply(names(nums), function(k) sprintf("| `%s` | %s | %s |", k, val(nums[[k]]), src(k)), "")
flat <- function(x, pre) if (is.list(x) && !is.null(names(x)) && any(vapply(x, is.list, TRUE)))
  unlist(lapply(names(x), function(n) flat(x[[n]], paste0(pre, ".", n))), recursive = FALSE) else setNames(list(x), pre)
chf <- if (is.null(ch)) list() else flat(ch, "charls")
crow <- vapply(names(chf), function(k) sprintf("| `%s` | %s | analysis/2x_charls_*.R -> outputs/charls/tables/ |", k, val(chf[[k]])), "")
notes <- if (file.exists("analysis/summary_notes.md")) readLines("analysis/summary_notes.md") else character(0)
writeLines(c("# Summary of outputs", "", sprintf("Generated %s from a full run of `run_all.R` (n_sims = %d, n_boot = %d).",
  format(Sys.time(), "%Y-%m-%d %H:%M"), cfg$n_sims, cfg$n_boot), "", notes, "",
  "## Every number (outputs/data/numbers.json)", "", "| Key | Value | Source |", "|---|---|---|", rows,
  if (length(crow)) c("", "## CHARLS replication (numbers.json key \"charls\"; FPG primary, HbA1c descriptives only)", "",
                      "| Key | Value | Source |", "|---|---|---|", crow)),
  file.path(cfg$paths$outputs, "SUMMARY.md"))
