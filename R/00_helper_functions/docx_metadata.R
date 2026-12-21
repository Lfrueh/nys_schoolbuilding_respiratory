#' Remove the "last modified by" name that Word files carry in their properties.
#' officer fills it in with the computer's user name, which would be published with
#' any table committed to a public repository.
#' ================================================

# Rewrites the file in place. Namespaced (no library calls) like the other helpers.
scrub_docx_metadata <- function(path) {
  tmp <- tempfile("docx_")
  dir.create(tmp)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  utils::unzip(path, exdir = tmp)

  core <- file.path(tmp, "docProps", "core.xml")
  xml <- readLines(core, warn = FALSE)
  xml <- gsub("(<cp:lastModifiedBy>)[^<]*(</cp:lastModifiedBy>)", "\\1\\2", xml)
  xml <- gsub("(<dc:creator>)[^<]*(</dc:creator>)", "\\1\\2", xml)
  writeLines(xml, core)

  # [Content_Types].xml first, as Word expects
  files <- list.files(tmp, recursive = TRUE, all.files = TRUE)
  files <- c(intersect("[Content_Types].xml", files), setdiff(files, "[Content_Types].xml"))
  # Build the new file beside the old one and swap it in, so a failure cannot lose
  # the original; zip::zip() reads `zipfile` relative to `root`, hence the full path
  new <- tempfile(fileext = ".docx")
  zip::zip(new, files, root = tmp, mode = "mirror")
  stopifnot(file.copy(new, path, overwrite = TRUE))
  unlink(new)
  invisible(path)
}
