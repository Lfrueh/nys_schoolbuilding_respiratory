#' Clean the hand-coded district open enrollment table and match it to the CCD
#' districts of each school year: open_enrollment (Y / N) and an
#' open_enrollment_flag that says how confident the call is. Districts that
#' require students to attend their zoned school (N) are the ones where the
#' crosswalk assignment is most likely to be right.
#' Needs internet (district directory from the Education Data Portal); run any
#' time after 00_get_federal_school_data.R.
#' Output: data/ccd/district_open_enrollment.rds (one row per CCD district and
#' school year) and results/data_prep/school_crosswalks/open_enrollment_*.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(readr)
library(here)

source(here("R", "00_helper_functions", "ccd_pull.R"))
source(here("R", "00_helper_functions", "open_enrollment.R"))

# Same convention as 00_get_federal_school_data.R: portal year = fall year, sch_yr_end + 1
SCH_YR_END <- 2005:2020
PORTAL_YEARS <- SCH_YR_END - 1
FIPS <- 36

## ===============================================
#' Imports ----
## ===============================================

# Open enrollment table ----
open_enrollment <- clean_open_enrollment(
  here("data", "district_openenrollment_info.xlsx")
)

# CCD districts ----
# District-level directory (one row per district, so each pull is small)
ccd_districts <- map(PORTAL_YEARS, \(y) {
  cat("district directory", y, "\n")
  retry_portal(\(...) {
    educationdata::get_education_data(
      level = "school-districts", source = "ccd", topic = "directory",
      filters = list(year = y, fips = FIPS), verbose = FALSE
    )
  }) |>
    mutate(sch_yr_end = y + 1L) |>
    select(leaid, sch_yr_end, state_leaid, lea_name, agency_type)
}) |>
  list_rbind()

## ===============================================
#' Match ----
## ===============================================

# Only regular districts matter: charters (agency type 7), BOCES and the
# NYC office are not in the school universe, and share code prefixes
district_open_enrollment <- ccd_districts |>
  filter(!(agency_type %in% 7), !grepl("BOCES|CHARTER", toupper(lea_name))) |>
  match_open_enrollment(open_enrollment = open_enrollment) |>
  select(-agency_type)

stopifnot(!anyDuplicated(district_open_enrollment[c("leaid", "sch_yr_end")]))

## ===============================================
#' Checks ----
## ===============================================

# Districts of the school universe (the ones that have kept schools) by call
# and confidence
schools <- readRDS(here("data", "ccd", "ccd_schools.rds")) |>
  filter(is.na(exclude_reason), nyc == 0) |>
  distinct(leaid, sch_yr_end)

matched <- schools |>
  left_join(district_open_enrollment, by = c("leaid", "sch_yr_end"))

cat("\nDistricts with kept schools: ",
    n_distinct(matched$leaid), "; without a CCD directory row: ",
    sum(is.na(matched$state_leaid)), " district-years\n", sep = "")

# Districts by call and confidence, in three school years
matched |>
  filter(sch_yr_end %in% c(2005, 2010, 2015, 2020)) |>
  count(sch_yr_end, open_enrollment_type, open_enrollment_flag) |>
  tidyr::pivot_wider(names_from = sch_yr_end, values_from = n,
                     values_fill = 0) |>
  print(n = Inf)

# Spreadsheet rows that matched no CCD district in any year
unmatched_rows <- open_enrollment |>
  anti_join(district_open_enrollment, by = "beds6") |>
  select(district_name, beds6, min_year, max_year, status, intra)
cat("\nSpreadsheet rows with no CCD district:", nrow(unmatched_rows), "\n")
print(unmatched_rows, n = 30)

## ===============================================
#' Exports ----
## ===============================================

saveRDS(district_open_enrollment, here("data", "ccd", "district_open_enrollment.rds"))
write_csv(
  count(matched, sch_yr_end, open_enrollment, open_enrollment_type,
        open_enrollment_flag),
  here("results", "data_prep", "school_crosswalks", "open_enrollment_summary.csv")
)
write_csv(unmatched_rows,
          here("results", "data_prep", "school_crosswalks",
               "open_enrollment_unmatched.csv"))
