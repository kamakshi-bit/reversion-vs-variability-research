# Reproduce every output from the raw data in one command:  Rscript run_all.R
# Settings come from config/analysis.yaml. Scripts run in order; each reads its
# inputs from outputs/ and writes there. Logs (config + sessionInfo) per script
# go to outputs/logs/.
if (file.exists("renv/activate.R")) source("renv/activate.R")
cfg <- yaml::read_yaml("config/analysis.yaml")
scripts <- c("analysis/01_load_stage.R", "analysis/02_observed.R", "analysis/03_null_models.R",
             "analysis/04_simulate.R", "analysis/05_excess.R", "analysis/06_calibration.R",
             "analysis/07_sensitivity.R", "analysis/08_tipping_point.R", "analysis/09_reverters.R",
             list.files("analysis", "^1[0-9]_.*\\.R$", full.names = TRUE))   # tables / figures when added
if (isTRUE(cfg$run_hmm_appendix) && file.exists("analysis/90_hmm_appendix.R")) scripts <- c(scripts, "analysis/90_hmm_appendix.R")
if (isTRUE(cfg$ablation_oldspec$run)) scripts <- c(scripts, "analysis/91_ablation_oldspec.R")
scripts <- c(scripts, list.files("analysis", "^2[0-9]_charls_.*\\.R$", full.names = TRUE))   # CHARLS replication
scripts <- c(scripts, "analysis/98_manuscript_numbers.R", "analysis/99_summary.R")
dir.create("outputs/logs", recursive = TRUE, showWarnings = FALSE)
for (s in scripts) {
  message("== ", s, "  ", format(Sys.time(), "%H:%M:%S"))
  st <- system2("Rscript", s, stdout = file.path("outputs/logs", sub("\\.R$", ".out", basename(s))), stderr = file.path("outputs/logs", sub("\\.R$", ".err", basename(s))))
  if (!identical(st, 0L)) stop(s, " failed; see outputs/logs/", sub("\\.R$", ".out", basename(s)))
}
message("== tests"); if (system2("Rscript", "tests/testthat.R") != 0) stop("unit tests failed")
message("done")
