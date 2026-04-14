
get_drive_data <- function(..., root = "drive") {
  # root = "drive" or "encrypted"
  root <- match.arg(root, choices = c("drive", "encrypted"))
  
  parts <- list(...)  # store the dots
  cfg <- config::get()
  
  # Select subpaths to search
  subpaths <- switch(
    root,
    drive     = c(cfg$project_subpaths$active, cfg$project_subpaths$archived),
    encrypted = c(cfg$project_subpaths$secure)
  )
  
  # Remove any NULL / empty strings
  subpaths <- subpaths[!is.null(subpaths) & nzchar(subpaths)]
  
  # Combine base path with subpaths
  roots <- file.path(cfg$base_paths[[root]], subpaths)
  
  # If no path elements provided, just return the first existing root
  if (length(parts) == 0) {
    for (candidate_root in roots) {
      if (dir.exists(candidate_root)) {
        return(normalizePath(candidate_root, winslash = "/", mustWork = FALSE))
      }
    }
    stop(
      "No path provided and no existing base directory found. Looked in:\n",
      paste(roots, collapse = "\n"),
      call. = FALSE
    )
  }
  
  # Otherwise, construct candidate paths normally
  candidate_paths <- sapply(roots, function(r) file.path(r, file.path(...)))
  
  for (candidate in candidate_paths) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, winslash = "/", mustWork = FALSE))
    }
  }
  
  stop(
    "Data not found. Looked in:\n",
    paste(candidate_paths, collapse = "\n"),
    call. = FALSE
  )
}
