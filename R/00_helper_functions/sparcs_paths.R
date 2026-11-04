#' Helper to build paths into the encrypted SPARCS folder.
#' Used by the scripts in R/01_prep_health_data/; needs config.yml in the
#' project root and the encrypted drive mounted.
#' ================================================

#' Path inside the SPARCS project folder on the encrypted drive
#'
#' The drive root differs by operating system and is set in config.yml, so no
#' script hard-codes a path.
#'
#' @param ... Path pieces below the SPARCS folder (e.g. "prepare-CCO-dataset").
#' @return Character path.
sparcs_path <- function(...) {
  cfg <- config::get(file = here::here("config.yml"))
  file.path(cfg$base_paths$encrypted, cfg$project_subpaths$secure, ...)
}
