#' Pull school-level covariates from the CCD (Education Data Portal) for school
#' years ending 2005-2020: urbanicity (locale), Title I, free / reduced-price
#' lunch counts and enrollment by race. Used only to describe which schools
#' have which building quality (04_run_analysis/03_eda_report.Rmd); the
#' crosswalks do not depend on it.
#' Needs internet; run any time after 00_pull_ccd.R (same years).
#' Output: data/ccd/ccd_school_covariates.rds (one row per school-year).
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(tidyr)
library(purrr)
library(here)

source(here("R", "00_helper_functions", "ccd_pull.R"))

# Same convention as 00_pull_ccd.R: portal year = fall year, sch_yr_end + 1
SCH_YR_END <- 2005:2020
PORTAL_YEARS <- SCH_YR_END - 1
FIPS <- 36

## ===============================================
#' Imports ----
## ===============================================

# Header 1 ----
## Directory fields ----
directory <- map(PORTAL_YEARS, \(y) {
  cat("directory", y, "\n")
  pull_directory_year(y, FIPS) |>
    mutate(year = y) |>
    # Columns missing in a year (e.g. direct certification before 2014) are
    # added as NA so the years bind
    select(any_of(c(
      "ncessch", "year", "urban_centric_locale", "title_i_status",
      "free_lunch", "reduced_price_lunch", "free_or_reduced_price_lunch",
      "direct_certification", "lunch_program", "enrollment"
    )))
}) |>
  list_rbind()

## Enrollment by race ----
race <- map(PORTAL_YEARS, \(y) {
  cat("race enrollment", y, "\n")
  pull_race_enrollment_year(y, FIPS) |>
    mutate(year = y)
}) |>
  list_rbind()

## ===============================================
#' Clean ----
## ===============================================

# Header 1 ----
## Race shares ----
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

## Lunch and locale ----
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

stopifnot(!anyDuplicated(covariates[c("ncessch", "sch_yr_end")]))

## ===============================================
#' Checks ----
## ===============================================

# Share of schools with each covariate, by year: gaps here limit section 2 of
# the report
covariates |>
  group_by(sch_yr_end) |>
  summarize(across(c(locale, title_i, pct_frl, pct_white),
                   \(x) round(100 * mean(!is.na(x)))),
            n = n()) |>
  print(n = Inf)

## ===============================================
#' Exports ----
## ===============================================

saveRDS(covariates, here("data", "ccd", "ccd_school_covariates.rds"))
