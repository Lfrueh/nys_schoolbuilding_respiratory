#' Helper to write parquet files that cannot be left half-written.
#' Used by 01_process_data_prdx.R and 02_deduplicate_prdx_data.R; no
#' dependencies to run beforehand.
#' ================================================

#' Write a parquet file through a temporary name and check it before use
#'
#' The data go to "<path>.tmp", the file's row count is read back from its
#' footer, and only then is it renamed to `path`. An interrupted write or a
#' drive hiccup therefore leaves the old file (or none) in place instead of a
#' corrupt one that fails later with a "thrift" error.
#'
#' @param x Data frame / data.table to write.
#' @param path Final file path.
#' @param ... Passed on to `arrow::write_parquet()` (e.g. `compression`).
#' @return `path`, invisibly.
write_parquet_atomic <- function(x, path, ...) {
  tmp <- paste0(path, ".tmp")
  on.exit(unlink(tmp), add = TRUE)

  arrow::write_parquet(x, sink = tmp, ...)

  n_written <- arrow::ParquetFileReader$create(tmp)$num_rows
  if (n_written != nrow(x)) {
    stop("Parquet check failed for ", basename(path), ": wrote ", n_written,
         " rows, expected ", nrow(x))
  }

  if (!file.rename(tmp, path)) stop("Could not move ", tmp, " to ", path)
  invisible(path)
}
