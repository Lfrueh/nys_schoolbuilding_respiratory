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
#' (3) Exclusions, at the end: matched sets with any missing exposure, or with a
#'     missing building condition (primary method), are
#'     dropped from both analytic datasets (existing files are filtered; no
#'     need to rebuild parts 1 and 2), and the cases and rows left after each
#'     exclusion are written to results/analytic/exclusions.txt.
#' Output: lf-dissertation-data/analytic_aim2/ (partitioned by year and
#' resp_icd_cat) and lf-dissertation-data/analytic_bcs/ (partitioned by
#' bcs_method and year) on the encrypted drive, and results/analytic/
#' exclusions.txt (counts only, no individual data).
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

# Years of the exposure dataset to (re)build; the default rebuilds everything
# from the CCO. Any subset works, e.g. 2017 alone: other years' files are left as
# they are. integer(0) skips the build (the existing dataset is then only
# checked, and the exclusions at the end still run). Note that the exclusion
# step moves the unfiltered data to *_pre_exclusions and stops if that folder
# already exists, so delete or move old ones before a full rerun.
YEARS <- 2005:2019

# Years of the building quality dataset to (re)build (as for YEARS)
BCS_YEARS <- 2005:2019

# Building quality by assignment method: cell-level values (block group x age
# x school year) made by 09_create_final_analytic_variables.R, one folder per
# method. They hold no health data, so they stay in the project's data folder.
BCS_VARS_PATH <- here("data", "analytic_vars")
BCS_METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")
BCS_OUT_PATH <- file.path(LF_PATH, "analytic_bcs")

# Block group ids must be 12-digit New York GEOIDs (state FIPS 36). The source
# BG_ID has a few malformed values (8-11 characters, no state prefix) that can
# never match the exposure or school files; "drop faulty GEOIDs" removes them
# (see the exclusions section). Used as a filter in both parts.
GEOID_REGEX <- "^36[0-9]{10}$"

# Counts of what each exclusion removes, written at the end of the script
# (cases and rows only, safe to keep in the project's results folder)
EXCLUSIONS_PATH <- here("results", "analytic", "exclusions.txt")
STUDY_YEARS <- 2005:2019

# Exclusion for missing exposure: a matched set (stratum) is dropped when any of
# its rows has a missing value in any exposure column at these lags. All 15 lags
# of all exposures by default, so the data left have no missing exposure
# values. Use 0 to require only lag 0 (a set is then kept even when a long
# lag, e.g. in early January 2005, is missing). Whole sets are dropped, never
# single days: a set with a missing control day would otherwise be compared
# against fewer control days than its neighbors.
REQUIRE_LAGS <- LAGS
REQUIRED_COLS <- paste0(rep(EXPOSURES, each = length(REQUIRE_LAGS)), "_lag", REQUIRE_LAGS)
LAG0_COLS <- paste0(EXPOSURES, "_lag0")

# Exclusion for missing building conditions: a matched set is also dropped when
# its school has no value (after the fill from other survey waves) for any of the
# conditions analysed in 05-07, in the primary assignment method. Every analysis
# then uses the same cases, with and without the building conditions. The sets are
# removed from all methods, so A-C are compared on the primary method's sample.
BCS_REQUIRED_METHOD <- "D"
BCS_REQUIRED_VARS <- c("water_intrusion_any", "mold_water_damage", "moisture_poor",
                       "intake_hazard_any", "ventilation_poor_adj",
                       "count_water_intrusion", "count_ventilation_faults")

# Respiratory groups that are not outcomes of this study. Respiratory failure
# (J96; 518.81, 518.83, 518.84) is no longer in resp_icd_prefixes(), but data built
# before that change still carry it, so those visits are left out here (they count
# with the visits without a respiratory primary diagnosis).
EXCLUDED_RESP_GROUPS <- "resp_failure"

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
  "school_year", "nyc", "year",
  # patient id, ICD version and diagnosis code: for the data checks (matched
  # sets of one patient, codes in each respiratory group)
  "upide", "icd_vers", "dx_cd"
)

## ===============================================
#' Exclusions ----
## ===============================================

# Cases and rows left after each exclusion ----
# Starts from the CCO (school-age visits and their control days) and filters
# down to the analytic population, in the order the builds below apply the
# filters. Faulty GEOIDs are dropped before the NYC flag is used: the flag is
# read off the first 5 digits of the id, so a malformed id is always "non-NYC"
# whether or not the visit was in NYC. The last exclusion (missing exposure) is
# applied to the analytic datasets at the end of the script. Arrow queries on
# the CCO only (counts come back, no individual records), so this is cheap to
# rerun.
cco <- open_dataset(CCO_PATH)

# One row of counts for a (lazy) set of rows: cases (case == 1) and all rows
# (cases plus control days)
count_step <- function(ds, step) {
  ds |>
    summarize(n_cases = sum(as.integer(case == 1), na.rm = TRUE), n_rows = n()) |>
    collect() |>
    mutate(step = step, .before = 1)
}

ds_years <- cco |> filter(year %in% STUDY_YEARS)
ds_resp <- ds_years |> filter(!is.na(resp_icd_cat), !resp_group %in% EXCLUDED_RESP_GROUPS)
ds_geoid <- ds_resp |> filter(!is.na(bg_id) & grepl(GEOID_REGEX, bg_id))
ds_non_nyc <- ds_geoid |> filter(nyc == 0)

exclusions <- bind_rows(
  count_step(ds_years, paste0("School-age visits, ", min(STUDY_YEARS), "-", max(STUDY_YEARS))),
  count_step(ds_resp, "Respiratory visits (resp_icd_cat not missing)"),
  count_step(ds_geoid, "Drop faulty GEOIDs (not a 12-digit 36... id)"),
  count_step(ds_non_nyc, "Drop NYC (analytic population)")
) |>
  mutate(
    cases_dropped = lag(n_cases) - n_cases,
    rows_dropped = lag(n_rows) - n_rows
  )

# The faulty ids themselves (distinct ids only), by length, for the record
# (written to exclusions.txt at the end of the script)
faulty_ids <- ds_resp |>
  filter(is.na(bg_id) | !grepl(GEOID_REGEX, bg_id)) |>
  distinct(bg_id) |>
  collect()
faulty_by_length <- table(nchar(faulty_ids$bg_id), useNA = "ifany")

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
           !resp_group %in% EXCLUDED_RESP_GROUPS,
           !is.na(bg_id) & grepl(GEOID_REGEX, bg_id),   # drop faulty GEOIDs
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
# Rows with no exposure match (e.g. a block group not in the exposure files).
# These are kept by the build (left join) and removed, with their matched
# sets, by the exclusion step at the end of the script.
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

print(case_count_summary, n = Inf)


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
           !resp_group %in% EXCLUDED_RESP_GROUPS,
           !is.na(bg_id) & grepl(GEOID_REGEX, bg_id),   # drop faulty GEOIDs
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

## ===============================================
#' Exclusions: matched sets with missing exposure ----
## ===============================================

# Which sets to drop ----
# Runs on the datasets built above (or built earlier: parts 1 and 2 need not be
# rerun). A matched set is dropped when any of its rows has a missing exposure
# value (REQUIRE_LAGS of every exposure) or when its school has no value for a
# building condition (BCS_REQUIRED_VARS, primary method): the same sets are removed from
# analytic_aim2 and from analytic_bcs, so the two stay in step. One year at a
# time, as Arrow queries, so only counts and the ids of the dropped sets (a
# few thousand strings) are held in memory.
any_missing <- function(cols) {
  tests <- lapply(cols, \(cl) rlang::expr(is.na(!!rlang::sym(cl))))
  Reduce(\(a, b) rlang::expr(!!a | !!b), tests)
}

count_cases_rows <- function(ds) {
  ds |>
    summarize(n_cases = sum(as.integer(case == 1), na.rm = TRUE), n_rows = n()) |>
    collect()
}

aim2_in <- open_dataset(OUT_PATH)

# Why a school has no building condition ----
# For the matched sets dropped for a missing building condition: no school was
# assigned to the case's block group x age x school year (no candidate school),
# a school was assigned but has no building record in any survey wave, or the
# school has a record but a required condition is missing. Uses the method D
# crosswalk and the school-level building values (both made by
# R/03_prep_school_data/, in the project's data folder). The cell-level version
# of this check is printed by 09_create_final_analytic_variables.R.
xw_required <- open_dataset(here("data", "crosswalks", BCS_REQUIRED_METHOD)) |>
  select(bg_id, age, sch_yr_end, ncessch) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end))
schools_with_bcs <- readRDS(here("data", "analytic_vars", "school_year_values.rds")) |>
  distinct(ncessch) |>
  pull(ncessch)

building_reasons <- function(ids, yr) {
  if (!length(ids)) {
    return(tibble(no_school = 0L, school_no_record = 0L, record_cond_missing = 0L))
  }
  cases <- open_dataset(BCS_OUT_PATH) |>
    filter(bcs_method == BCS_REQUIRED_METHOD, year == yr, case == 1,
           stratum_id %in% ids) |>
    select(stratum_id, bg_id, age, ccdate) |>
    collect() |>
    as_tibble() |>
    mutate(age = as.integer(age),
           # visits from September on belong to the school year ending next June
           sch_yr_end = pmin(lubridate::year(ccdate) +
                               as.integer(lubridate::month(ccdate) >= SCHOOL_YEAR_START_MONTH),
                             BCS_MAX_SCHOOL_YEAR)) |>
    left_join(xw_required, by = c("bg_id", "age", "sch_yr_end"))
  tibble(no_school = sum(is.na(cases$ncessch)),
         school_no_record = sum(!is.na(cases$ncessch) & !cases$ncessch %in% schools_with_bcs),
         record_cond_missing = sum(!is.na(cases$ncessch) & cases$ncessch %in% schools_with_bcs))
}


drop_log <- map(STUDY_YEARS, \(yr) {
  d_yr <- aim2_in |> filter(year == yr)
  any_ids <- d_yr |> filter(!!any_missing(REQUIRED_COLS)) |>
    distinct(stratum_id) |> collect() |> pull(stratum_id)
  lag0_ids <- d_yr |> filter(!!any_missing(LAG0_COLS)) |>
    distinct(stratum_id) |> collect() |> pull(stratum_id)
  # sets whose school has no value for a required building condition
  bcs_ids <- open_dataset(BCS_OUT_PATH) |>
    filter(bcs_method == BCS_REQUIRED_METHOD, year == yr) |>
    filter(!!any_missing(BCS_REQUIRED_VARS)) |>
    distinct(stratum_id) |> collect() |> pull(stratum_id)
  all_ids <- union(any_ids, bcs_ids)
  bcs_reasons <- building_reasons(bcs_ids, yr)
  before <- count_cases_rows(d_yr)
  count_ids <- \(ids) if (length(ids)) {
    count_cases_rows(filter(d_yr, stratum_id %in% ids))
  } else {
    tibble(n_cases = 0L, n_rows = 0L)
  }
  dropped <- count_ids(all_ids)
  dropped_expo <- count_ids(any_ids)
  list(
    ids = all_ids,
    counts = tibble(year = yr, sets_dropped = length(all_ids),
                    sets_exposure = length(any_ids),
                    of_which_lag0 = length(lag0_ids),
                    sets_building_only = length(setdiff(bcs_ids, any_ids)),
                    bcs_reasons,
                    cases_before = before$n_cases, rows_before = before$n_rows,
                    cases_dropped = dropped$n_cases, rows_dropped = dropped$n_rows,
                    cases_dropped_exposure = dropped_expo$n_cases)
  )
})
drop_counts <- list_rbind(map(drop_log, "counts"))
drop_ids <- unlist(map(drop_log, "ids"))
print(drop_counts, n = Inf)

## Drop them ----
# The cleaned data are written to new folders, checked, and only then swapped
# in under the old names (so every script keeps reading analytic_aim2 and
# analytic_bcs); the unfiltered folders are kept next to them as
# *_pre_exclusions and can be deleted once the result looks right. Skipped
# when there is nothing to drop (so a rerun does not rewrite the data).
swap_in <- function(new_path, old_path) {
  backup <- paste0(old_path, "_pre_exclusions")
  if (dir.exists(backup)) {
    stop(backup, " already exists; move or delete it first")
  }
  stopifnot(file.rename(old_path, backup), file.rename(new_path, old_path))
}

if (length(drop_ids) > 0) {
  AIM2_NEW <- paste0(OUT_PATH, "_new")
  BCS_NEW <- paste0(BCS_OUT_PATH, "_new")
  unlink(c(AIM2_NEW, BCS_NEW), recursive = TRUE)

  # Exposure dataset
  aim2_in |>
    filter(!stratum_id %in% drop_ids) |>
    write_dataset(AIM2_NEW, format = "parquet",
                  partitioning = c("year", "resp_icd_cat"), compression = "snappy")
  aim2_rows_after <- count_cases_rows(open_dataset(AIM2_NEW))
  stopifnot(aim2_rows_after$n_rows == sum(drop_counts$rows_before) - sum(drop_counts$rows_dropped))

  # Building quality dataset (every method loses the same rows)
  bcs_in <- open_dataset(BCS_OUT_PATH)
  bcs_in |>
    filter(!stratum_id %in% drop_ids) |>
    write_dataset(BCS_NEW, format = "parquet",
                  partitioning = c("bcs_method", "year"), compression = "snappy")
  bcs_rows_after <- open_dataset(BCS_NEW) |> count(bcs_method) |> collect()
  stopifnot(all(bcs_rows_after$n == aim2_rows_after$n_rows))

  swap_in(AIM2_NEW, OUT_PATH)
  swap_in(BCS_NEW, BCS_OUT_PATH)
  cat("Dropped", format(length(drop_ids), big.mark = ","), "matched sets. Unfiltered data kept in",
      paste0(OUT_PATH, "_pre_exclusions"), "and", paste0(BCS_OUT_PATH, "_pre_exclusions"), "\n")
} else {
  cat("No matched sets with missing exposure or building conditions: nothing to drop.\n")
}

## Write exclusions.txt ----
# The analytic population, counted from the final analytic_aim2
final_counts <- open_dataset(OUT_PATH) |>
  filter(year %in% STUDY_YEARS) |>
  count_cases_rows() |>
  mutate(step = paste0("Drop matched sets with missing exposure (lags ",
                       min(REQUIRE_LAGS), "-", max(REQUIRE_LAGS), ") or building condition"),
         .before = 1)

exclusions_all <- bind_rows(select(exclusions, step, n_cases, n_rows), final_counts) |>
  mutate(
    cases_dropped = lag(n_cases) - n_cases,
    rows_dropped = lag(n_rows) - n_rows
  )

dir.create(dirname(EXCLUSIONS_PATH), recursive = TRUE, showWarnings = FALSE)
fmt <- \(x) format(x, big.mark = ",", trim = TRUE)
writeLines(c(
  "Exclusions for the analytic datasets (01_build_analytic_dataset.R)",
  paste("Written:", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "Cases = case days; rows = case days plus their control days.",
  "",
  paste0(formatC(c("Step", exclusions_all$step), width = -64),
         formatC(c("Cases", fmt(exclusions_all$n_cases)), width = 12),
         formatC(c("Rows", fmt(exclusions_all$n_rows)), width = 14),
         formatC(c("Cases dropped", fmt(exclusions_all$cases_dropped)), width = 16),
         formatC(c("Rows dropped", fmt(exclusions_all$rows_dropped)), width = 15)),
  "",
  paste0("Faulty GEOIDs: ", nrow(faulty_ids), " distinct ids among respiratory visits."),
  paste0("  Length of id (characters): ",
         paste0(names(faulty_by_length), " = ", faulty_by_length, collapse = "; ")),
  "",
  "Matched sets dropped for missing exposure or building condition, by year (this run; zero if already applied):",
  paste0("  ", format(drop_counts$year), ": ", fmt(drop_counts$sets_dropped), " sets (",
         fmt(drop_counts$sets_exposure), " missing exposure, ",
         fmt(drop_counts$of_which_lag0), " of them at lag 0; ",
         fmt(drop_counts$sets_building_only), " missing a building condition only), ",
         fmt(drop_counts$cases_dropped), " cases, ", fmt(drop_counts$rows_dropped), " rows"),
  "",
  "Cases dropped for a missing building condition, by reason (this run; zero if already applied):",
  paste0("  No assigned school (no candidate school): ", fmt(sum(drop_counts$no_school))),
  paste0("  School assigned, no building record in any survey wave: ",
         fmt(sum(drop_counts$school_no_record))),
  paste0("  School with a building record, a required condition missing: ",
         fmt(sum(drop_counts$record_cond_missing)))
), EXCLUSIONS_PATH)
cat(readLines(EXCLUSIONS_PATH), sep = "\n")
