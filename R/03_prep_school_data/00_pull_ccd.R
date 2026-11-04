#' Pull the NY CCD school directory and grade-level enrollment for school
#' years ending 2005-2020 from the Urban Institute Education Data Portal.
#' Needs internet (a few minutes); no scripts to run beforehand.
#' Output: data/ccd/ccd_schools.rds (one row per school-year) and
#' data/ccd/ccd_grade_enrollment.rds (one row per school-grade-year).
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(here)

source(here("R", "00_helper_functions", "ccd_pull.R"))

dir.create(here("data", "ccd"), showWarnings = FALSE)

# The portal's `year` is the FALL year, so school year 2005-06 is 2005. The
# crosswalk is keyed by school year END, so portal year + 1.
SCH_YR_END <- 2005:2020
PORTAL_YEARS <- SCH_YR_END - 1
FIPS <- 36

## ===============================================
#' Imports ----
## ===============================================

# Header 1 ----
## Directory ----
directory <- map(PORTAL_YEARS, \(y) {
  cat("directory", y, "... ")
  pulled <- pull_directory_year(y, FIPS)
  cat(nrow(pulled), "schools\n")
  pulled
}) |>
  list_rbind()

## Grade-level enrollment ----
grade_enrollment <- map(PORTAL_YEARS, \(y) {
  cat("grade enrollment", y, "... ")
  pulled <- pull_grade_enrollment_year(y, FIPS) |>
    mutate(year = y)
  cat(nrow(pulled), "school-grades\n")
  pulled
}) |>
  list_rbind()

## ===============================================
#' Clean ----
## ===============================================

# Header 1 ----
## Schools ----
# Coordinates are kept as given for each year (no filling across years); how
# many are missing is reported below rather than patched.
schools <- directory |>
  flag_excluded_schools() |>
  mutate(
    sch_yr_end = year + 1L,
    latitude = na_special_codes(latitude),
    longitude = na_special_codes(longitude),
    enrollment = na_special_codes(enrollment)
  ) |>
  select(
    ncessch, leaid, sch_yr_end, school_name, lea_name, latitude, longitude,
    county_code, nyc, school_level, school_type, school_status, charter,
    magnet, lowest_grade_offered, highest_grade_offered, enrollment,
    exclude_reason
  )

# The portal's school_type is mis-coded in some years (e.g. only 10 special
# ed schools in 2009 vs ~90 elsewhere), so a school excluded in any year is
# excluded in all of them.
schools <- schools |>
  group_by(ncessch) |>
  mutate(exclude_reason = first(na.omit(exclude_reason), default = NA_character_)) |>
  ungroup()

stopifnot(!anyDuplicated(schools[c("ncessch", "sch_yr_end")]))

## Grade enrollment ----
# Grades come back as the portal's codes; 0 = K. A missing or suppressed
# count is NA, not 0, so a school is only "serving" a grade if it reports > 0
# students there.
grade_enrollment <- grade_enrollment |>
  mutate(
    sch_yr_end = year + 1L,
    enrollment = na_special_codes(enrollment)
  ) |>
  select(ncessch, sch_yr_end, grade, enrollment)

stopifnot(!anyDuplicated(grade_enrollment[c("ncessch", "sch_yr_end", "grade")]))

## ===============================================
#' Checks ----
## ===============================================

# Schools kept, by reason and year
schools |>
  count(sch_yr_end, exclude_reason) |>
  tidyr::pivot_wider(names_from = exclude_reason, values_from = n) |>
  print(n = Inf)

# Kept non-NYC schools with no coordinates, by year
schools |>
  filter(is.na(exclude_reason), nyc == 0) |>
  group_by(sch_yr_end) |>
  summarize(n = n(), n_no_coords = sum(is.na(latitude) | is.na(longitude))) |>
  print(n = Inf)

## ===============================================
#' Exports ----
## ===============================================

saveRDS(schools, here("data", "ccd", "ccd_schools.rds"))
saveRDS(grade_enrollment, here("data", "ccd", "ccd_grade_enrollment.rds"))
