#' Assign each non-NYC block group x grade x school year to the district(s)
#' serving that grade, by share of BG area. Grade is computed per district
#' (LOGRADE-HIGRADE), so two ages in the same BG can get different districts.
#' Run after 00_pull_ccd.R and 01_prep_geography.R.
#' Output: data/geography/bg_district_overlap.rds (polygon overlap),
#' data/geography/bg_grade_district.rds (all districts >= 1% overlap, with
#' `is_primary`) and results/data_prep/school_crosswalks/district_assignment_summary.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(tidyr)
library(sf)
library(readr)
library(here)

source(here("R", "00_helper_functions", "district_overlap.R"))

# Overlaps under this are treated as digitizing slivers, as before
MIN_PCT_OVERLAP <- 1
NYC_COUNTIES <- c("005", "047", "061", "081", "085")

## ===============================================
#' Imports ----
## ===============================================

bgs <- readRDS(here("data", "shape", "bg2010_ny.rds")) |>
  filter(!substr(bg_id, 3, 5) %in% NYC_COUNTIES)
districts <- readRDS(here("data", "shape", "districts_ny.rds"))
boundary_for <- readRDS(here("data", "geography", "boundary_for_sch_yr_end.rds"))
schools <- readRDS(here("data", "ccd", "ccd_schools.rds"))
grade_enrollment <- readRDS(here("data", "ccd", "ccd_grade_enrollment.rds"))

## ===============================================
#' BG x district overlap, per boundary file ----
## ===============================================

# Header 1 ----
## Intersect ----
overlap <- districts |>
  group_split(boundary_year) |>
  map(\(d) {
    cat("overlap for boundary year", unique(d$boundary_year), "\n")
    bg_district_overlap(bgs, d)
  }) |>
  list_rbind() |>
  filter(pct_bg_area >= MIN_PCT_OVERLAP)

saveRDS(overlap, here("data", "geography", "bg_district_overlap.rds"))

## ===============================================
#' Expand to grade and school year ----
## ===============================================

# Header 1 ----
## Grades served ----
# Grade 0 = K = age 5, grade 12 = age 17. PreK-only districts have no grade
# in 0-12 and drop out.
bg_grade_district <- overlap |>
  mutate(
    lograde = pmax(lograde, 0L),
    higrade = pmin(higrade, 12L)
  ) |>
  filter(lograde <= higrade) |>
  mutate(grade = map2(lograde, higrade, seq)) |>
  unnest(grade) |>
  # Each school year end borrows one boundary file (2005 and 2007 reuse a
  # neighbouring year)
  inner_join(boundary_for, by = "boundary_year",
             relationship = "many-to-many") |>
  mutate(age = grade + 5L)

## Primary district ----
# Max overlap among the districts that serve this grade. Ties (rare) go to
# the lower leaid so the result is reproducible; they are counted below.
bg_grade_district <- bg_grade_district |>
  group_by(bg_id, grade, sch_yr_end) |>
  mutate(
    n_districts = n(),
    max_overlap = max(pct_bg_area),
    n_tied_primary = sum(pct_bg_area == max_overlap),
    is_primary = pct_bg_area == max_overlap &
      leaid == min(leaid[pct_bg_area == max_overlap])
  ) |>
  ungroup() |>
  mutate(overlap_flag = overlap_flag(max_overlap))

## Does the district have a school for this grade? ----
# A district can serve a grade on paper (e.g. non-operating districts that
# send students elsewhere) without running a school for it. This only
# flags it; what to do about it is decided in the school assignment step.
districts_with_school <- grade_enrollment |>
  filter(enrollment > 0) |>
  inner_join(
    schools |> filter(is.na(exclude_reason), nyc == 0) |>
      select(ncessch, sch_yr_end, leaid),
    by = c("ncessch", "sch_yr_end")
  ) |>
  distinct(leaid, grade, sch_yr_end) |>
  mutate(district_has_school = TRUE)

bg_grade_district <- bg_grade_district |>
  left_join(districts_with_school, by = c("leaid", "grade", "sch_yr_end")) |>
  mutate(district_has_school = coalesce(district_has_school, FALSE)) |>
  select(bg_id, grade, age, sch_yr_end, boundary_year, leaid, district_type,
         pct_bg_area, is_primary, n_districts, n_tied_primary, overlap_flag,
         district_has_school)

## ===============================================
#' Checks ----
## ===============================================

# Header 1 ----
## Coverage and quality ----
# BG x grade x year cells with no district at all
n_bgs <- n_distinct(bgs$bg_id)
expected <- n_bgs * 13 * length(unique(boundary_for$sch_yr_end))
cat("BG-grade-years:", expected, " with a district:",
    n_distinct(bg_grade_district$bg_id, bg_grade_district$grade,
               bg_grade_district$sch_yr_end), "\n")

summary_by_year_grade <- bg_grade_district |>
  filter(is_primary) |>
  group_by(sch_yr_end, grade) |>
  summarize(
    n_bg = n(),
    n_tied = sum(n_tied_primary > 1),
    n_multi_district = sum(n_districts > 1),
    pct_excellent = 100 * mean(overlap_flag == "Excellent"),
    pct_good = 100 * mean(overlap_flag == "Good"),
    pct_fair = 100 * mean(overlap_flag == "Fair"),
    pct_poor = 100 * mean(overlap_flag == "Poor"),
    pct_primary_no_school = 100 * mean(!district_has_school),
    .groups = "drop"
  )

summary_by_year_grade |>
  group_by(sch_yr_end) |>
  summarize(across(c(n_bg, pct_excellent, pct_poor, pct_primary_no_school),
                   mean)) |>
  print(n = Inf)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

saveRDS(bg_grade_district, here("data", "geography", "bg_grade_district.rds"))
write_csv(summary_by_year_grade,
          here("results", "data_prep", "school_crosswalks", "district_assignment_summary.csv"))
