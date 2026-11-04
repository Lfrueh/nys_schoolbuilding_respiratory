#' Helper to read messy SPARCS csv files without losing any rows.
#' Used by 01_process_data_prdx.R; no dependencies to run beforehand.
#' ================================================

#' Read a csv, setting aside rows with the wrong number of fields
#'
#' Some SPARCS rows are misaligned (embedded commas, broken lines). Skipping
#' them silently would lose cases, so rows whose field count differs from the
#' header's are written to their own file for recovery and the rest are read
#' as character. A row-count check stops the run if anything went missing.
#'
#' @param csv Path to the csv.
#' @param bad_dir Folder for the file of misaligned rows (NULL = not written).
#' @param return_bad If TRUE, return a list with the misaligned rows too.
#' @param verbose Print progress.
#' @return A data.table (all character), or a list when `return_bad = TRUE`.
zero_loss_fread <- function(csv, bad_dir = NULL, return_bad = FALSE,
                            verbose = TRUE) {
  if (verbose) cat("\nReading:", basename(csv), "\n")
  if (!is.null(bad_dir)) dir.create(bad_dir, showWarnings = FALSE, recursive = TRUE)

  lines <- readLines(csv, warn = FALSE, encoding = "UTF-8")
  if (length(lines) == 0) stop("File is empty")

  header <- lines[1]
  expected_cols <- length(strsplit(header, ",", fixed = TRUE)[[1]])

  # quote = "" so stray quotation marks do not merge rows
  field_counts <- utils::count.fields(csv, sep = ",", quote = "",
                                      blank.lines.skip = FALSE)
  data_counts <- field_counts[-1]
  good_idx <- which(data_counts == expected_cols) + 1
  bad_idx <- which(data_counts != expected_cols) + 1

  if (verbose) {
    cat("Expected columns:", expected_cols, "\n")
    cat("Good rows:", length(good_idx), " Bad rows:", length(bad_idx), "\n")
  }

  bad_file <- NULL
  if (length(bad_idx) > 0 && !is.null(bad_dir)) {
    bad_file <- file.path(
      bad_dir, paste0(tools::file_path_sans_ext(basename(csv)), "_BAD_ROWS.csv")
    )
    writeLines(c(header, lines[bad_idx]), bad_file)
    if (verbose) cat("Bad rows written to:", bad_file, "\n")
  }

  if (length(good_idx) == 0) stop("No valid rows detected in file.")

  # Reading from the cleaned text, not the file, guarantees fread sees only
  # well-formed rows
  dat <- data.table::fread(
    text = c(header, lines[good_idx]),
    colClasses = "character", sep = ",", quote = "",
    na.strings = c("", '""'), showProgress = FALSE
  )

  if (length(lines) - 1 != nrow(dat) + length(bad_idx)) {
    stop("ROW COUNT MISMATCH - data loss detected")
  }
  if (verbose) cat("Zero-loss read complete.\n")

  if (return_bad) {
    return(list(data = dat, bad_rows = lines[bad_idx], bad_file = bad_file))
  }
  dat
}
