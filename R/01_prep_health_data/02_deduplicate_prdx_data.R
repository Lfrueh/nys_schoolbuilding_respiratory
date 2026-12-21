#' Take the primary-diagnosis SPARCS files from 01 and deduplicate them so
#' there is one row per case (case_id = patient + admit date), keeping only
#' geocoded records with a diagnosis, admitted from 2005 on. Outpatient records
#' are first restricted to emergency department claims (clm_type_cd "E").
#' Run after 01_process_data_prdx.R. Needs the encrypted drive mounted.
#' Output: data/03_clean_deduplicated/<patient type>/{parquet,csv} on the
#' encrypted drive.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(data.table)
library(arrow)
library(parallel)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "sparcs_write.R"))

PROCESSED_BASE <- sparcs_path("prepare-CCO-dataset", "data", "02_processed_prdx")
CLEAN_BASE <- sparcs_path("prepare-CCO-dataset", "data", "03_clean_deduplicated")

# Fixed at 4 (not detectCores() - 1): each worker holds a whole year of
# SPARCS in memory, so more workers run out of RAM before they run out of cores
N_CORES <- 4

# NULL runs every year. To redo only some files, set the two-digit years,
# e.g. c("11"), and run the whole script.
YEARS_TO_RUN <- NULL

## ===============================================
#' Functions ----
## ===============================================

# Deduplicate one patient type ----
clean_data <- function(patient_type = c("inpatients", "outpatients")) {
  patient_type <- match.arg(patient_type)

  raw_path <- file.path(PROCESSED_BASE, patient_type, "parquet")
  processed_path <- file.path(CLEAN_BASE, patient_type)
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

  clean_file <- function(file, out_parquet, out_csv, ed_only = FALSE) {
    tryCatch({
      dat <- as.data.table(read_parquet(file, as_data_frame = FALSE))
      file_name_raw <- tools::file_path_sans_ext(basename(file))

      # Outpatient files: keep emergency department claims only (clm_type_cd "E";
      # the others are "A" ambulatory surgery and "O" other outpatient). Done
      # before the deduplication below, so a same-day non-ED claim cannot be the
      # "first row" that stands in for an ED visit. The extract we received is
      # all "E", so this is a safeguard (n_not_ed should be 0).
      n_not_ed <- 0L
      if (ed_only) {
        n_not_ed <- sum(!dat$clm_type_cd %in% "E")
        dat <- dat[clm_type_cd %in% "E"]
      }

      # Only the primary diagnosis was kept in 01, so duplicates differ in
      # procedure or payer information we do not use; the first row is kept
      dat_clean <- dat[!duplicated(case_id), .(
        # Visit
        admit_dt, admit_day, admit_hr, disch_dt, USER_disch_yr,
        # claim type (A/E/I/O) kept so later scripts can check it; emerg_admit_ind
        # ("Y" = inpatient admitted through the ED) is NA for outpatients
        clm_type_cd, emerg_admit_ind, USER_clm_trans_id,
        # Hospital
        fac_name, hosp_cnty_cd, fac_id,
        # Patient
        upide, case_id,
        BG_ID, pat_addr_city, pat_addr_cnty_cd, pat_addr_zip5,
        race_ethnic_cd, pat_ethnic_cd, resid_cd, gender_cd, age,
        payr_src_cd,
        # Diagnosis
        dx_cd, DX_VERS_TYPE_CD, svc_catgy_cd
      )]

      # Geocoded, with a diagnosis, and admitted from 2005 on (the first year
      # with exposure data)
      dat_clean <- dat_clean[!is.na(BG_ID) & !is.na(dx_cd) &
                               as.numeric(admit_dt) > 20041231]

      stopifnot(!anyDuplicated(dat_clean$case_id))

      n_rows <- nrow(dat_clean)
      cat("[ok]", file_name_raw, "|", format(n_rows, big.mark = ","), "rows\n")

      file_name <- paste0(file_name_raw, "_dedupe")
      write_parquet_atomic(dat_clean,
                           file.path(out_parquet, paste0(file_name, ".parquet")),
                           compression = "snappy")
      fwrite(dat_clean, file.path(out_csv, paste0(file_name, ".csv")),
             sep = ",", na = "", row.names = FALSE, showProgress = FALSE)

      rm(dat, dat_clean)
      list(success = TRUE, file = file_name_raw, n_rows = n_rows,
           n_not_ed = n_not_ed, error = NULL)
    }, error = function(e) {
      list(success = FALSE, file = basename(file), n_rows = NA,
           n_not_ed = NA, error = e$message)
    })
  }

  cat("Processing", length(raw_files), "files using", N_CORES, "cores...\n\n")

  if (N_CORES > 1 && length(raw_files) > 1) {
    cl <- makeCluster(N_CORES)
    on.exit(stopCluster(cl), add = TRUE)
    clusterExport(cl, c("out_parquet", "out_csv", "write_parquet_atomic"),
                  envir = environment())
    clusterEvalQ(cl, {
      library(data.table)
      library(arrow)
    })
    results <- parLapply(cl, raw_files, clean_file,
                         out_parquet = out_parquet, out_csv = out_csv,
                         ed_only = patient_type == "outpatients")
  } else {
    results <- lapply(raw_files, clean_file,
                      out_parquet = out_parquet, out_csv = out_csv,
                      ed_only = patient_type == "outpatients")
  }

  # Rows removed because they were not ED claims (outpatients only)
  if (patient_type == "outpatients") {
    cat("Non-ED outpatient rows removed:",
        format(sum(vapply(results, \(x) x$n_not_ed %||% 0L, numeric(1)),
                   na.rm = TRUE), big.mark = ","), "\n")
  }

  # A failed file would silently shrink the dataset, so stop instead
  errors <- Filter(function(x) !x$success, results)
  if (length(errors)) {
    for (e in errors) cat("  -", e$file, ":", e$error, "\n")
    stop(length(errors), " file(s) failed; processing stopped.")
  }
  # Every input file must have an output: a year that silently did not run
  # would otherwise show up much later as a collapse in that year's cases
  expected <- paste0(tools::file_path_sans_ext(basename(raw_files)),
                     "_dedupe.parquet")
  missing <- setdiff(expected, list.files(out_parquet))
  if (length(missing)) {
    stop("No output written for: ", paste(missing, collapse = ", "))
  }
  cat("All", length(results), "files processed successfully\n")

  gc(verbose = FALSE)
  invisible(results)
}

## ===============================================
#' Run ----
## ===============================================

clean_data("inpatients")
clean_data("outpatients")
