#' Take the raw SPARCS 2005-2019 files (inpatient and outpatient), keep only
#' primary diagnoses and non-newborns, and save them as parquet and csv. Rows
#' the csv reader had to set aside are recovered at the end.
#' Needs the encrypted drive mounted. These files may still have duplicates
#' from variables we are unlikely to use (procedure code, payer); 02 removes
#' them.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(data.table)
library(arrow)
library(parallel)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "sparcs_read.R"))
source(here("R", "00_helper_functions", "sparcs_write.R"))

RAW_BASE <- sparcs_path("prepare-CCO-dataset", "data", "01_raw")
PROCESSED_BASE <- sparcs_path("prepare-CCO-dataset", "data", "02_processed_prdx")

# SPARCS file years are two-digit (05 = 2005)
FILE_YEARS <- sprintf("%02d", 5:20)

# NULL runs every year. To redo only some files (e.g. one that failed or was
# corrupted), set the two-digit years, e.g. c("11"), and run the whole script.
YEARS_TO_RUN <- NULL

## ===============================================
#' Functions ----
## ===============================================

## Filter one patient type ----
# Inpatients and outpatients are run separately because their files differ in
# size. One bad file must not stop the cluster, so errors are returned as
# values and the failed files are re-run one by one.
filter_data <- function(patient_type = c("inpatients", "outpatients")) {
  patient_type <- match.arg(patient_type)

  raw_path <- file.path(RAW_BASE, patient_type)
  processed_path <- file.path(PROCESSED_BASE, patient_type)
  out_parquet <- file.path(processed_path, "parquet")
  out_csv <- file.path(processed_path, "csv")
  dir.create(out_parquet, showWarnings = FALSE, recursive = TRUE)
  dir.create(out_csv, showWarnings = FALSE, recursive = TRUE)

  raw_files <- list.files(raw_path, full.names = TRUE)
  if (!is.null(YEARS_TO_RUN)) {
    raw_files <- raw_files[grepl(
      paste0("_(", paste(YEARS_TO_RUN, collapse = "|"), ")(\\.|_)"),
      basename(raw_files)
    )]
  }

  process_file <- function(csv, out_parquet, out_csv) {
    tryCatch({
      # Everything is read as character: fread is faster than read_csv but
      # less forgiving, which zero_loss_fread() makes up for
      dat <- setDT(zero_loss_fread(
        csv, bad_dir = file.path(processed_path, "bad_rows")
      ))

      # case_id (patient + admit date) is the visit id used for deduplication
      dat_filtered <- dat[dx_type_cd == "PR" & newborn_ind == "0"][
        , case_id := paste0(upide, admit_dt)
      ]

      file_name <- paste0(tools::file_path_sans_ext(basename(csv)), "_prdx")
      write_parquet_atomic(dat_filtered,
                           file.path(out_parquet, paste0(file_name, ".parquet")))
      fwrite(dat_filtered, file.path(out_csv, paste0(file_name, ".csv")))

      rm(dat, dat_filtered)
      # A short pause keeps the encrypted drive from being overloaded
      Sys.sleep(0.1)

      list(file = csv, status = "success", message = NA_character_)
    }, error = function(e) {
      list(file = csv, status = "error", message = conditionMessage(e))
    })
  }

  n_cores <- max(1, detectCores() - 1)
  cat("Processing", length(raw_files), "files using", n_cores, "cores...\n")

  if (n_cores > 1 && length(raw_files) > 1) {
    cl <- makeCluster(n_cores)
    on.exit(stopCluster(cl), add = TRUE)
    clusterExport(cl, c("out_parquet", "out_csv", "zero_loss_fread",
                        "write_parquet_atomic"), envir = environment())
    # Workers need the same packages as this session
    clusterEvalQ(cl, {
      library(data.table)
      library(arrow)
    })
    results <- parLapply(cl, raw_files, process_file,
                         out_parquet = out_parquet, out_csv = out_csv)
  } else {
    results <- lapply(raw_files, process_file,
                      out_parquet = out_parquet, out_csv = out_csv)
  }

  res_dt <- rbindlist(results, fill = TRUE)
  errors <- res_dt[status == "error"]
  cat("\nTotal errors:", nrow(errors), "\n")
  print(errors)

  if (nrow(errors) > 0) {
    cat("\nRe-running failed files sequentially...\n")
    retry <- lapply(errors$file, process_file,
                    out_parquet = out_parquet, out_csv = out_csv)
    print(rbindlist(retry, fill = TRUE))
  }

  invisible(res_dt)
}

## Recover set-aside rows ----
# Rows with a stray comma or broken line were written to *_BAD_ROWS.csv by
# zero_loss_fread(). Many are still usable (they have a block group), so they
# are appended to that year's output here.
recover_bad_rows <- function(year, patient_type, echo_console = TRUE) {
  base_dir <- file.path(PROCESSED_BASE, patient_type)
  bad_dir <- file.path(base_dir, "bad_rows")
  log_file <- file.path(base_dir, "badrow_recovery_log.txt")

  log_msg <- function(...) {
    msg <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", paste0(...))
    write(msg, file = log_file, append = TRUE)
    if (echo_console) cat(msg, "\n")
  }

  log_msg("=== Recovering bad rows for ", patient_type, " 20", year, " ===")

  bad_file <- list.files(bad_dir, pattern = paste0("_", year, ".*BAD_ROWS"),
                         full.names = TRUE)
  if (length(bad_file) == 0) {
    log_msg("No bad-row file found")
    return(invisible(NULL))
  }
  bad_file <- bad_file[1]
  log_msg("Reading: ", basename(bad_file))

  bad <- fread(bad_file, colClasses = "character", fill = Inf, quote = "",
               sep = ",", na.strings = c("", '""'), showProgress = FALSE)
  log_msg("Rows in bad file: ", nrow(bad))
  if (!"BG_ID" %in% names(bad)) stop("BG_ID column not found in bad rows file")

  # Same filter as the main files, plus a block group (rows without one cannot
  # be linked to exposure)
  recovered <- bad[!is.na(BG_ID) & BG_ID != "" &
                     dx_type_cd == "PR" & newborn_ind == "0"]
  if (nrow(recovered) == 0) {
    log_msg("Nothing usable to append")
    return(invisible(NULL))
  }
  # The main files carry case_id; without it every recovered row would have
  # NA and be collapsed into one by the deduplication in 02
  recovered[, case_id := paste0(upide, admit_dt)]

  main_csv <- list.files(file.path(base_dir, "csv"),
                         pattern = paste0("_", year, "_prdx\\.csv$"),
                         full.names = TRUE)[1]
  main_parquet <- list.files(file.path(base_dir, "parquet"),
                             pattern = paste0("_", year, "_prdx\\.parquet$"),
                             full.names = TRUE)[1]
  if (is.na(main_csv) || is.na(main_parquet)) stop("Main output files not found")

  existing <- as.data.table(read_parquet(main_parquet))

  # Re-running must not append the same rows twice, and the column order has
  # to match the main files so the csv stays aligned
  recovered <- recovered[!case_id %in% existing$case_id]
  log_msg("Recovered usable rows not already present: ", nrow(recovered))
  if (nrow(recovered) == 0) return(invisible(NULL))
  setcolorder(recovered, names(existing))

  fwrite(recovered, file = main_csv, append = TRUE)
  write_parquet_atomic(rbindlist(list(existing, recovered), fill = TRUE),
                       main_parquet)
  log_msg("Append complete.")
}

## ===============================================
#' Run ----
## ===============================================

filter_data("inpatients")
filter_data("outpatients")

for (patient_type in c("outpatients", "inpatients")) {
  for (yr in if (is.null(YEARS_TO_RUN)) FILE_YEARS else YEARS_TO_RUN) {
    recover_bad_rows(year = yr, patient_type = patient_type)
  }
}









