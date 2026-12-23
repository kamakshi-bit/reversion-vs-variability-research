#' Read the analysis config.
#' @param path Path to the YAML config.
#' @return Named list.
load_config <- function(path = "config/analysis.yaml") yaml::read_yaml(path)

#' Log sessionInfo() and the config for this run to outputs/logs/.
#' @param cfg Config list. @param script Name of the calling script.
log_run <- function(cfg, script) {
  dir <- file.path(cfg$paths$outputs, "logs")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  # Intermediates folder is not shipped (gitignored); create it so a fresh clone runs.
  dir.create(file.path(cfg$paths$outputs, "data"), recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, paste0(script, ".log"))
  writeLines(c(paste("run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "",
               "config:", yaml::as.yaml(cfg), "sessionInfo:",
               utils::capture.output(utils::sessionInfo())), f)
  invisible(f)
}

#' Add or replace entries in numbers.json (name -> value, optional CI).
#' @param cfg Config list. @param ... Named values; each a scalar or a list(value, lo, hi).
record_numbers <- function(cfg, ...) {
  f <- cfg$paths$numbers_json
  cur <- if (file.exists(f)) jsonlite::read_json(f) else list()
  new <- list(...)
  cur[names(new)] <- new
  dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
  jsonlite::write_json(cur[order(names(cur))], f, auto_unbox = TRUE, pretty = TRUE, digits = NA)
}

#' Source all general functions and one dataset's functions.
#' @param dataset Dataset folder under datasets/.
source_all <- function(dataset = NULL) {
  for (f in list.files("R", "\\.R$", full.names = TRUE)) source(f)
  if (!is.null(dataset))
    for (f in list.files(file.path("datasets", dataset), "\\.R$", full.names = TRUE)) source(f)
}
