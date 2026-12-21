#' Build the case and control rows of a time-stratified case-crossover (CCO)
#' dataset: each health case gets one row for its own date (case = 1) and one
#' row for every other day of the same month, year and day of week (case = 0).
#' No exposures are attached; they are pulled from the per-exposure files made
#' by 01_create_lagged_exposures.R when the analytic dataset is built, joining
#' on bg_id and ccdate.
#' Run after R/01_prep_health_data/04_create_schoolage_dataset.R. Needs the
#' encrypted drive mounted.
#' Output: lf-dissertation-data/cco/ on the encrypted drive, partitioned by
#' year, nyc and icd_cat.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(data.table)
library(arrow)
library(dplyr)
library(lubridate)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")

# 04_create_schoolage_dataset.R writes "health-only" (ages 5-17, with
# resp_icd_cat); change this to use the full health data instead
HEALTH_PATH <- file.path(LF_PATH, "health-only")

SAVE_PATH <- file.path(LF_PATH, "cco")

YEARS <- 2005:2019

## ===============================================
#' Build CCO by year ----
## ===============================================

# Function ----
# One year at a time, written straight to disk: cases and control days only
# match within a year, and nothing has to be kept in memory between years
build_cco_year <- function(yr) {
  ## Cases ----
  health_yr <- open_dataset(HEALTH_PATH) |>
    dplyr::filter(as.numeric(substr(admit_dt, 1, 4)) == yr) |>
    collect() |>
    as.data.table()

  health_yr[, case_date := as.Date(as.character(admit_dt), format = "%Y%m%d")]

  # A case without a valid admit date has no control days
  health_yr <- health_yr[!is.na(case_date)]

  health_yr[, `:=`(
    dow = lubridate::wday(case_date),
    ym = lubridate::floor_date(case_date, "month"),
    year = lubridate::year(case_date)
  )]

  # Year is in the id so strata stay unique when the years are combined
  health_yr[, stratum_id := paste0(year, "_", nyc, "_", icd_cat, "_", .I)]

  # School level bands, the same as AGE_BANDS in analysis_run.R: elementary
  # (5-10), middle (11-13), high (14-17)
  health_yr[, age_cat := fcase(
    as.numeric(age) >= 5 & as.numeric(age) <= 10, 1L,
    as.numeric(age) >= 11 & as.numeric(age) <= 13, 2L,
    as.numeric(age) >= 14 & as.numeric(age) <= 17, 3L,
    default = NA_integer_
  )]

  # 0 for July and August (school not in session), 1 otherwise
  health_yr[, school_year := fifelse(
    lubridate::month(case_date) %in% c(7, 8), 0L, 1L
  )]

  ## Calendar of possible control days ----
  calendar <- data.table(
    ccdate = seq(as.Date(paste0(yr, "-01-01")), as.Date(paste0(yr, "-12-31")),
                 by = "day")
  )
  calendar[, `:=`(
    dow = lubridate::wday(ccdate),
    ym = lubridate::floor_date(ccdate, "month")
  )]

  ## Join ----
  # Every day in the case's month with the same day of week (4 or 5 days,
  # including the case day itself)
  cco_yr <- calendar[health_yr, on = .(ym, dow), allow.cartesian = TRUE]

  cco_yr[, case := fifelse(ccdate == case_date, 1L, 0L)]
  cco_yr[, c("ym", "dow") := NULL]

  # Each stratum must have exactly one case row
  stopifnot(cco_yr[, sum(case), by = stratum_id][, all(V1 == 1L)])

  cco_yr[]
}

# Run ----
# Each year is its own partition, so writing them one by one is safe
for (yr in YEARS) {
  cat("Year", yr, "...\n")
  cco_yr <- build_cco_year(yr)

  write_dataset(
    cco_yr,
    path = SAVE_PATH,
    partitioning = c("year", "nyc", "icd_cat"),
    format = "parquet",
    existing_data_behavior = "overwrite"
  )

  cat("  rows:", format(nrow(cco_yr), big.mark = ","), " cases:",
      format(sum(cco_yr$case), big.mark = ","), "\n")
  rm(cco_yr)
  gc(verbose = FALSE)
}

## ===============================================
#' Checks ----
## ===============================================

# Each case should have 4 or 5 rows (its weekday occurs 4-5 times a month)
test <- open_dataset(file.path(SAVE_PATH, "year=2010")) |>
  collect() |>
  as.data.table()

print(test[, .N, by = stratum_id][, .N, by = .(rows_per_stratum = N)])
