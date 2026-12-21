#' Pull federal school and district data for school years ending 2005-2020 from the
#' Education Data Portal: the NY CCD school directory and grade enrollment, school
#' covariates from the CCD (urbanicity, Title I, free / reduced-price lunch,
#' enrollment by race, gaps filled from the same school's nearby years) and district
#' child poverty from the Census SAIPE.
#' Needs internet (a few minutes); no scripts to run beforehand.
#' Output (data/ccd/): ccd_schools.rds (one row per school-year),
#' ccd_grade_enrollment.rds (school-grade-year), ccd_school_covariates.rds
#' (school-year) and saipe_district_poverty.rds (district-year).
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(tidyr)
library(purrr)
library(here)

source(here("R", "00_helper_functions", "ccd_pull.R"))
source(here("R", "00_helper_functions", "ccd_fill.R"))

dir.create(here("data", "ccd"), showWarnings = FALSE)

# The portal's `year` is the FALL year, so school year 2005-06 is 2005. The
# crosswalk is keyed by school year END, so portal year + 1.
SCH_YR_END <- 2005:2020
PORTAL_YEARS <- SCH_YR_END - 1
FIPS <- 36

## ===============================================
#' Imports ----
## ===============================================

# Directory ----
directory <- map(PORTAL_YEARS, \(y) {
  cat("directory", y, "... ")
  pulled <- pull_directory_year(y, FIPS)
  cat(nrow(pulled), "schools\n")
  pulled
}) |>
  list_rbind()

# Grade-level enrollment ----
grade_enrollment <- map(PORTAL_YEARS, \(y) {
  cat("grade enrollment", y, "... ")
  pulled <- pull_grade_enrollment_year(y, FIPS) |>
    mutate(year = y)
  cat(nrow(pulled), "school-grades\n")
  pulled
}) |>
  list_rbind()

# Enrollment by race ----
race <- map(PORTAL_YEARS, \(y) {
  cat("race enrollment", y, "\n")
  pull_race_enrollment_year(y, FIPS) |>
    mutate(year = y)
}) |>
  list_rbind()

# District child poverty (SAIPE) ----
# The SAIPE estimate year is a calendar year, matched to the school year that
# starts that fall (sch_yr_end = year + 1), as for the CCD above.
saipe <- map(PORTAL_YEARS, \(y) {
  cat("SAIPE", y, "\n")
  retry_portal(\(...) {
    educationdata::get_education_data(
      level = "school-districts", source = "saipe",
      filters = list(year = y, fips = FIPS), verbose = FALSE
    )
  })
}) |>
  list_rbind()

## ===============================================
#' Clean ----
## ===============================================

# Schools ----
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

# Grade enrollment ----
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

# School covariates ----
# Urbanicity, Title I, lunch and race shares come from the same directory pull as
# the schools above.
# Race shares ----
# Counts of -1, -2, -3 are the portal's missing / not-applicable / suppressed
# codes. Shares use the race-specific counts over the race total.
race_wide <- race |>
  mutate(
    enrollment = na_special_codes(enrollment),
    race = c(`1` = "white", `2` = "black", `3` = "hispanic",
             `99` = "total")[as.character(race)]
  ) |>
  pivot_wider(names_from = race, values_from = enrollment,
              names_prefix = "n_") |>
  mutate(
    pct_white = 100 * n_white / n_total,
    pct_black = 100 * n_black / n_total,
    pct_hispanic = 100 * n_hispanic / n_total
  )

# Lunch and locale ----
# Free or reduced-price lunch share: the combined count where the portal has
# it, otherwise free + reduced. Reporting changed when schools could use
# community eligibility, so the share is only comparable within years that
# have a count; missing years are left NA, not filled.
covariates <- directory |>
  mutate(
    across(c(free_lunch, reduced_price_lunch, free_or_reduced_price_lunch,
             enrollment), na_special_codes),
    frl_n = coalesce(free_or_reduced_price_lunch,
                     if_else(is.na(free_lunch) | is.na(reduced_price_lunch),
                             NA_real_, free_lunch + reduced_price_lunch)),
    pct_frl = if_else(enrollment > 0, pmin(100 * frl_n / enrollment, 100),
                      NA_real_),
    sch_yr_end = year + 1L,
    locale = suppressWarnings(as.integer(urban_centric_locale)),
    locale_group = case_when(
      locale %in% 11:13 ~ "city",
      locale %in% 21:23 ~ "suburb",
      locale %in% 31:33 ~ "town",
      locale %in% 41:43 ~ "rural"
    ),
    title_i = case_when(title_i_status %in% c(1, 2, 3, 4, 5) ~ 1L,
                        title_i_status == 6 ~ 0L)
  ) |>
  left_join(
    select(race_wide, ncessch, year, pct_white, pct_black, pct_hispanic),
    by = c("ncessch", "year")
  ) |>
  select(ncessch, sch_yr_end, locale, locale_group, title_i_status, title_i,
         pct_frl, pct_white, pct_black, pct_hispanic)

# Fill gaps from the same school's nearby years ----
# Some years are missing a whole variable (locale before school year 2006-07, free /
# reduced-price lunch in 2010, 2012 and 2016, a few schools in other years). Each
# gap takes the value from the school's closest year within FILL_WINDOW years
# (ties to the earlier year; see fill_nearest_year()). `*_filled` columns mark the
# filled rows. Title I is not filled (not used in the analysis).
# Free lunch reporting changed around 2014-15 (community eligibility); a 2-year
# window can cross that, so use `pct_frl_filled` to check results without it.
FILL_WINDOW <- 2
covariates <- covariates |>
  fill_nearest_year("locale_group", FILL_WINDOW, also = "locale", flag = "locale_filled") |>
  fill_nearest_year("pct_frl", FILL_WINDOW) |>
  fill_nearest_year("pct_white", FILL_WINDOW) |>
  fill_nearest_year("pct_black", FILL_WINDOW) |>
  fill_nearest_year("pct_hispanic", FILL_WINDOW)

stopifnot(!anyDuplicated(covariates[c("ncessch", "sch_yr_end")]))

# District child poverty ----
# Percent of children aged 5-17 (in families) below the poverty line, the usual
# SAIPE child poverty measure (the portal gives a proportion). Defined the same
# way in every year, so it can describe school SES across the whole study period
# (the lunch-based measures change meaning over time).
district_poverty <- saipe |>
  transmute(leaid = as.character(leaid),
            sch_yr_end = as.integer(year) + 1L,
            district_child_poverty = 100 * est_population_5_17_poverty_pct,
            n_children_5_17 = est_population_5_17)

stopifnot(!anyDuplicated(district_poverty[c("leaid", "sch_yr_end")]))

# Attach each school's district poverty to the school covariates (the school's
# district that year, from the directory above), so downstream scripts read one file
covariates <- covariates |>
  left_join(select(schools, ncessch, sch_yr_end, leaid), by = c("ncessch", "sch_yr_end")) |>
  left_join(select(district_poverty, leaid, sch_yr_end, district_child_poverty),
            by = c("leaid", "sch_yr_end"))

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

# Share of schools with each covariate, by year: gaps here limit section 2 of
# the report
covariates |>
  group_by(sch_yr_end) |>
  summarize(across(c(locale_group, title_i, pct_frl, pct_white, district_child_poverty),
                   \(x) round(100 * mean(!is.na(x)))),
            n = n()) |>
  print(n = Inf)

# Districts with a SAIPE estimate, by year
district_poverty |>
  group_by(sch_yr_end) |>
  summarize(n = n(), pct_missing = round(100 * mean(is.na(district_child_poverty)), 1)) |>
  print(n = Inf)

## ===============================================
#' Exports ----
## ===============================================

saveRDS(schools, here("data", "ccd", "ccd_schools.rds"))
saveRDS(grade_enrollment, here("data", "ccd", "ccd_grade_enrollment.rds"))
saveRDS(covariates, here("data", "ccd", "ccd_school_covariates.rds"))
saveRDS(district_poverty, here("data", "ccd", "saipe_district_poverty.rds"))
