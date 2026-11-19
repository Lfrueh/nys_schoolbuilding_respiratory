#' Build the analytic datasets from the non-NYC respiratory case and control rows
#' of the CCO dataset:
#' (1) analytic_aim2: with the lagged exposures (heat index, temperature,
#'     PM2.5) joined on block group and date. Humidity is left out.
#' (2) analytic_bcs: with the building quality variables of each school
#'     assignment method (A, B, C, D) joined on block group, age and school
#'     year, partitioned by method.
#' Everything runs as an Arrow query and is written straight to disk, so
#' nothing is held in R's memory; filter and select from the results with
#' open_dataset() before collecting.
#' Run after R/02_assign_exposures/01_create_lagged_exposures.R and
#' 02_create_cco_dataset.R (and, for the building quality part,
#' R/03_prep_school_data/09_create_final_analytic_variables.R). Needs the
#' encrypted drive mounted.
#' Output: lf-dissertation-data/analytic_aim2/ (partitioned by year and
#' resp_icd_cat) and lf-dissertation-data/analytic_bcs/ (partitioned by
#' bcs_method and year) on the encrypted drive.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(arrow)
library(dplyr)
library(tidyverse)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
LF_PATH <- sparcs_path("lf-dissertation-data")
CCO_PATH <- file.path(LF_PATH, "cco")

# One folder per exposure, as written by 01_create_lagged_exposures.R
EXPOSURE_PATH <- file.path(LF_PATH, "env-exposures", "maxlag_14")

OUT_PATH <- file.path(LF_PATH, "analytic_aim2")

# Temperature and heat index each in min, mean and max, plus PM2.5. Every
# exposure brings one column per lag; unwanted lags can be dropped at the
# select() when the data are pulled in, so all of them are kept here.
EXPOSURES <- c(
  "heatindex_min", "heatindex_mean", "heatindex_max",
  "temp_min", "temp_mean", "temp_max",
  "pm25"
)
LAGS <- 0:14

# Years of the exposure dataset to (re)build. Any subset works, e.g. 2017
# alone: other years' files are left as they are. Use integer(0) to skip this
# part (the existing dataset is then only checked).
YEARS <- integer(0)

# Years of the building quality dataset to (re)build; integer(0) skips it
BCS_YEARS <- 2005:2019

# Building quality by assignment method: cell-level values (block group x age
# x school year) made by 09_create_final_analytic_variables.R, one folder per
# method. They hold no health data, so they stay in the project's data folder.
BCS_VARS_PATH <- here("data", "analytic_vars")
BCS_METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")
BCS_OUT_PATH <- file.path(LF_PATH, "analytic_bcs")

# A visit belongs to the school year that ends the following June when it is
# in September or later; July and August count with the year just ended.
# (The CCO's school_year column flags July and August as "not in session".)
SCHOOL_YEAR_START_MONTH <- 9L

# Last school year with a school crosswalk (2019-20). Visits from September 2019
# belong to school year 2020; the 2015 building quality wave carries over to it.
BCS_MAX_SCHOOL_YEAR <- 2020L

# Columns kept from the CCO rows: keys, outcome labels and geography. The
# exposures stay in analytic_aim2 (join on stratum_id and ccdate), so the
# lagged exposure columns are not repeated for every method.
BCS_KEEP_COLS <- c(
  "stratum_id", "ccdate", "case", "case_date", "bg_id", "age", "age_cat",
  "icd_cat", "resp_icd_cat", "resp_group", "asthma_exacerbation",
  "school_year", "nyc", "year"
)

## ===============================================
#' PART 1. Exposures: build one month ----
## ===============================================

# Join the lagged exposures to one month of cases and controls ----
## build_month() ----
# A month at a time keeps the joined exposure tables small (about 15,000 block
# groups x ~30 days per exposure). All control days of a case fall in the
# case's month, so months never need to see each other.
build_month <- function(yr, month) {
  first_day <- as.Date(sprintf("%d-%02d-01", yr, month))
  last_day <- seq(first_day, by = "month", length.out = 2)[2] - 1

  # Non-NYC respiratory cases and their control days. resp_icd_cat is NA for
  # non-respiratory visits. county_fips (the 3 digits after the state) is added
  # for geographic filtering later.
  rows <- open_dataset(CCO_PATH) |>
    filter(year == yr, nyc == 0, !is.na(resp_icd_cat),
           ccdate >= first_day, ccdate <= last_day) |>
    mutate(county_fips = substr(bg_id, 3, 5))

  n_rows <- rows |> count() |> collect() |> pull(n)
  if (n_rows == 0) return(invisible(0))

  for (v in EXPOSURES) {
    lag_cols <- paste0(v, "_lag", LAGS)

    # Keys are cast to the types of the CCO columns so the join matches
    # whatever type the exposure files were written with
    expo <- open_dataset(file.path(EXPOSURE_PATH, v)) |>
      filter(year == yr) |>
      mutate(
        bg_id = cast(block_group, string()),
        ccdate = cast(date, date32())
      ) |>
      filter(ccdate >= first_day, ccdate <= last_day) |>
      select(all_of(c("bg_id", "ccdate", lag_cols)))

    # left_join keeps every case/control row; any without an exposure show up
    # as NA and are counted in the checks below
    rows <- left_join(rows, expo, by = c("bg_id", "ccdate"))
  }

  write_dataset(
    rows,
    path = OUT_PATH,
    format = "parquet",
    partitioning = c("year", "resp_icd_cat"),
    # The month is in the file name so months do not overwrite each other
    basename_template = sprintf("part-%d-%02d-{i}.parquet", yr, month),
    compression = "snappy",
    existing_data_behavior = "overwrite"
  )

  n_rows
}

## ===============================================
#' PART 1. Exposures: run ----
## ===============================================

# Old files of the years being rebuilt are removed first. Files are named by
# year and month, so a rerun normally replaces them, but a leftover file from
# an earlier run that wrote more pieces for a month would stay and duplicate
# rows. (Not done inside write_dataset() with "delete_matching": it would also
# delete the earlier months of the same year written moments before.)
unlink(file.path(OUT_PATH, paste0("year=", YEARS)), recursive = TRUE)

expected <- list()
for (yr in YEARS) {
  for (month in 1:12) {
    cat("Year", yr, "month", month, "...")
    n <- build_month(yr, month)
    cat(format(n, big.mark = ","), "rows\n")
    expected[[paste(yr, month)]] <- n
  }
}

## ===============================================
#' PART 1. Exposures: checks ----
## ===============================================

# Row counts and missing exposures ----
## Rows written vs expected ----
# The join must neither drop nor duplicate rows (counted for the years just
# built, so a single-year run is checked against its own rows)
analytic <- open_dataset(OUT_PATH)
n_written <- analytic |>
  filter(year %in% YEARS) |>
  count() |>
  collect() |>
  pull(n)
cat("\nRows expected:", format(sum(unlist(expected)), big.mark = ","),
    " written:", format(n_written, big.mark = ","), "\n")
stopifnot(n_written == sum(unlist(expected)))

## Rows with no exposure match ----
# Rows with no exposure match (e.g. a block group not in the exposure files)
miss_exprs <- paste0("sum(as.integer(is.na(", EXPOSURES, "_lag0)))") |>
  setNames(paste0("n_missing_", EXPOSURES))
missing <- analytic |>
  summarize(!!!rlang::parse_exprs(miss_exprs)) |>
  collect()
print(missing)

## Rows by year and outcome ----
case_count_summary <- analytic |>
  count(year, resp_icd_cat) |>
  collect() |>
  arrange(year, resp_icd_cat)

case_count_summary |>
  group_by(year) |>
  mutate(total_visits = sum(n)) |>
  ggplot() + 
  geom_line(aes(x = year, y = n, color = resp_icd_cat))


## ===============================================
#' PART 2. Building quality: build one month ----
## ===============================================

# Join building quality (all methods) to one month of cases and controls ----
## build_bcs_month() ----
# Same month-at-a-time design as above. All rows of a month share one school
# year (the controls are in the case's month), so each month joins to a single
# school year of building quality values, a few hundred thousand cells per
# method. The join keys are block group, age at the visit (age 5 = K, as in
# the crosswalks) and school year end. A left join keeps every row; rows whose
# block group, age and school year have no value (a school with no building
# quality record in any wave) get NA.
build_bcs_month <- function(yr, month) {
  first_day <- as.Date(sprintf("%d-%02d-01", yr, month))
  last_day <- seq(first_day, by = "month", length.out = 2)[2] - 1
  sch_yr <- min(yr + as.integer(month >= SCHOOL_YEAR_START_MONTH),
                BCS_MAX_SCHOOL_YEAR)

  rows <- open_dataset(CCO_PATH) |>
    filter(year == yr, nyc == 0, !is.na(resp_icd_cat),
           ccdate >= first_day, ccdate <= last_day) |>
    mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr))

  n_rows <- rows |> count() |> collect() |> pull(n)
  if (n_rows == 0) return(invisible(0))

  rows <- select(rows, all_of(BCS_KEEP_COLS), sch_yr_end)

  for (m in BCS_METHODS) {
    bq <- open_dataset(file.path(BCS_VARS_PATH, m)) |>
      filter(sch_yr_end == sch_yr) |>
      select(-method)

    write_dataset(
      left_join(rows, bq, by = c("bg_id", "age", "sch_yr_end")) |>
        mutate(bcs_method = m),
      path = BCS_OUT_PATH,
      format = "parquet",
      partitioning = c("bcs_method", "year"),
      basename_template = sprintf("part-%d-%02d-{i}.parquet", yr, month),
      compression = "snappy",
      existing_data_behavior = "overwrite"
    )
  }

  n_rows
}

## ===============================================
#' PART 2. Building quality: run ----
## ===============================================

# Old files of the years being rebuilt are removed first, as above
for (m in BCS_METHODS) {
  unlink(file.path(BCS_OUT_PATH, paste0("bcs_method=", m),
                   paste0("year=", BCS_YEARS)), recursive = TRUE)
}

bcs_expected <- list()
for (yr in BCS_YEARS) {
  for (month in 1:12) {
    cat("BCS: year", yr, "month", month, "...")
    n <- build_bcs_month(yr, month)
    cat(format(n, big.mark = ","), "rows per method\n")
    bcs_expected[[paste(yr, month)]] <- n
  }
}

## ===============================================
#' PART 2. Building quality: checks ----
## ===============================================

# Rows per method and % missing ----
# Each method must have exactly the rows built (the join must neither drop nor
# duplicate rows), and the share of rows with no building quality value is
# shown by method
analytic_bcs <- open_dataset(BCS_OUT_PATH)

bcs_rows_by_method <- analytic_bcs |>
  filter(year %in% BCS_YEARS) |>
  count(bcs_method) |>
  collect()
print(bcs_rows_by_method)
stopifnot(all(bcs_rows_by_method$n == sum(unlist(bcs_expected))))

# The building quality variables are the value columns of the method folders
# (not the _obs / _filled share columns)
bcs_value_vars <- setdiff(
  names(open_dataset(file.path(BCS_VARS_PATH, BCS_METHODS[1]))),
  c("bg_id", "grade", "age", "sch_yr_end", "method", "bq_any_obs",
    "campus_link_share")
)
bcs_value_vars <- bcs_value_vars[!grepl("_(obs|filled)$", bcs_value_vars)]

# (Arrow cannot run anonymous functions inside across(), so the expressions
# are written out)
bcs_miss_exprs <- paste0("mean(as.integer(is.na(", bcs_value_vars, "))) * 100") |>
  setNames(paste0("pct_missing_", bcs_value_vars))
bcs_missing <- analytic_bcs |>
  filter(year %in% BCS_YEARS) |>
  group_by(bcs_method) |>
  summarize(!!!rlang::parse_exprs(bcs_miss_exprs)) |>
  collect()
print(bcs_missing)
