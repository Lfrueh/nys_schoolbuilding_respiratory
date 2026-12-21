#' Convert the environmental exposure predictions to readable units and create
#' lagged exposures (lag 0 to maxlag days) for linkage to the health data.
#' Each exposure gets its own set of parquet files (partitioned by year) and
#' is built one year at a time, because the full panel x all exposures x all
#' lags does not fit in memory. Later scripts then read only the exposures
#' they need. Needs the encrypted drive mounted; no scripts to run first.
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

# Raw daily exposure predictions by block group (in the data-preparation project
# folder on the encrypted drive, not in lf-dissertation-data)
RAW_EXPO_PATH <- sparcs_path("prepare-CCO-dataset", "data", "01_raw",
                             "environmental_exposures", "predictions.parquet")

MAXLAG <- 14

# Exposure files are in centikelvin (K x 100), so degrees Celsius are
# value / 100 - 273.15
K_TO_C <- 273.15

FIRST_YEAR <- 2005
LAST_YEAR <- 2019

EXPO_VARS <- c(
  "temp_min", "temp_mean", "temp_max",
  "humid_min", "humid_mean", "humid_max",
  "heatindex_min", "heatindex_mean", "heatindex_max",
  "pm25"
)

# Columns every exposure file carries, so each can be used on its own
KEY_COLS <- c("block_group", "date", "month", "dow", "ym")

# Raw column of each variable: temperatures are *_cK, PM2.5 is in 10 ng/m3
ck_vars <- setdiff(EXPO_VARS, "pm25")
raw_cols <- c(paste0(ck_vars, "_cK"), "pm25_10ng_m3")

# One folder per exposure: <out_root>/<exposure>/year=YYYY/
out_root <- file.path(LF_PATH, "env-exposures",
                      sprintf("maxlag_%d", MAXLAG))

## ===============================================
#' Functions ----
## ===============================================

# Read a date window ----
# Only the needed columns and dates are read, so the full 85-million-row file
# is never held in memory. The date column can be text or a real date, so the
# filter values are matched to its type.
exposures_ds <- open_dataset(RAW_EXPO_PATH)
date_is_text <- grepl("string", exposures_ds$schema$GetFieldByName("date")$type$ToString())

read_window <- function(from, to) {
  lo <- if (date_is_text) format(from) else from
  hi <- if (date_is_text) format(to) else to

  exposures_ds |>
    select(all_of(c("block_group", "date", raw_cols))) |>
    filter(date >= lo, date <= hi) |>
    collect() |>
    setDT()
}

# Units and date variables ----
prep_window <- function(dt) {
  ck_cols <- paste0(ck_vars, "_cK")
  dt[, (ck_vars) := lapply(.SD, \(x) x / 100 - K_TO_C), .SDcols = ck_cols]

  # pm25 is stored in units of 10 ng/m3, so x 0.01 gives ug/m3
  dt[, `:=`(pm25 = pm25_10ng_m3 * 0.01, date = as.IDate(date))]
  dt[, year := lubridate::year(date)]
  dt[, c(ck_cols, "pm25_10ng_m3") := NULL]
  dt[, `:=`(
    dow = lubridate::wday(date),
    month = lubridate::month(date),
    ym = lubridate::floor_date(date, "month")
  )]

  # Sorted by block group and date, which the lagging relies on
  setkey(dt, block_group, date)
  dt
}

# Lag one exposure ----
# Returns the key columns plus <var>_lag0 ... <var>_lag<MAXLAG>. The unlagged
# column is dropped because lag 0 is the same values.
add_lags <- function(window, v, yr) {
  dt <- window[, c(KEY_COLS, "year", v), with = FALSE]

  lag_names <- paste0(v, "_lag", 0:MAXLAG)
  dt[, (lag_names) := shift(get(v), n = 0:MAXLAG, type = "lag"),
     by = block_group]
  dt[, (v) := NULL]

  # The buffer days before January only exist to feed the lags; year stays
  # because it is the partition column
  dt[year == yr]
}

## ===============================================
#' Build lagged exposures by year ----
## ===============================================

# Each year also reads the MAXLAG days before it, so lags in early January
# come from the previous December. They are dropped again before writing.
# 2005 has no earlier data, so its first days have NA lags, as before.
for (yr in FIRST_YEAR:LAST_YEAR) {
  cat("Year", yr, "...\n")

  window <- prep_window(read_window(
    from = as.Date(paste0(yr, "-01-01")) - MAXLAG,
    to = as.Date(paste0(yr, "-12-31"))
  ))

  # shift() counts rows, so every block group needs one row per day in the
  # window; a gap would silently misalign the lags
  n_days <- as.integer(max(window$date) - min(window$date)) + 1L
  stopifnot(all(window[, .N, by = block_group]$N == n_days))

  for (v in EXPO_VARS) {
    dt <- add_lags(window, v, yr)

    write_dataset(
      dt,
      path = file.path(out_root, v),
      format = "parquet",
      partitioning = "year",
      compression = "snappy",
      existing_data_behavior = "overwrite"
    )
  }

  rm(window, dt)
  gc(verbose = FALSE)
}

## ===============================================
#' Checks ----
## ===============================================

# Rows per year should be the same for every exposure (block groups x days),
# and the lag-14 column should only be NA in the first two weeks of 2005
for (v in EXPO_VARS) {
  counts <- open_dataset(file.path(out_root, v)) |>
    count(year) |>
    collect() |>
    arrange(year)
  cat(v, ":", paste(counts$n, collapse = " "), "\n")
}

na_check <- open_dataset(file.path(out_root, "pm25")) |>
  filter(is.na(pm25_lag14)) |>
  summarize(n = n(), last_date = max(date)) |>
  collect()
print(na_check)
