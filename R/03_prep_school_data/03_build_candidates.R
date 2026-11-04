#' Build the candidate schools of every non-NYC block group x grade x school
#' year: the schools of the serving district that enroll the grade, with
#' distance to the BG population-weighted centroid. Shared input of all four
#' assignment methods.
#' Run after 00_pull_ccd.R, 01_prep_geography.R and 02_assign_districts.R.
#' Output: data/candidates/ (parquet, partitioned by sch_yr_end) and
#' results/data_prep/school_crosswalks/candidates_summary.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(sf)
library(arrow)
library(readr)
library(here)

source(here("R", "00_helper_functions", "district_overlap.R"))
source(here("R", "00_helper_functions", "candidates.R"))

CRS_WORK <- 5070

## ===============================================
#' Imports ----
## ===============================================

bg_grade_district <- readRDS(here("data", "geography", "bg_grade_district.rds"))
bg_centroids <- readRDS(here("data", "geography", "bg_centroids_2010.rds"))
schools <- readRDS(here("data", "ccd", "ccd_schools.rds"))
grade_enrollment <- readRDS(here("data", "ccd", "ccd_grade_enrollment.rds"))

## ===============================================
#' Serving district ----
## ===============================================

# Header 1 ----
## Fallback to the next district ----
# Decided with the project owner: when the largest-overlap district runs no
# school for the grade (mostly grades 7-12 in districts that tuition older
# students out), the next-largest overlapping district that does is used and
# flagged, rather than leaving the child unassigned.
serving <- pick_serving_district(bg_grade_district)

n_cells <- n_distinct(bg_grade_district$bg_id, bg_grade_district$grade,
                      bg_grade_district$sch_yr_end)
cat("BG-grade-years:", n_cells, " with a serving district:", nrow(serving),
    " via fallback:", sum(serving$district_fallback), "\n")

## ===============================================
#' Candidate schools ----
## ===============================================

# Header 1 ----
## Schools that enroll the grade ----
# "Serving" a grade = reporting more than 0 students in it that year. This is
# stricter than the grade range in the directory, which is often too wide.
grade_schools <- grade_enrollment |>
  filter(enrollment > 0) |>
  rename(grade_enrollment = enrollment) |>
  inner_join(
    schools |>
      filter(is.na(exclude_reason), nyc == 0) |>
      select(ncessch, sch_yr_end, leaid, school_name, latitude, longitude,
             school_enrollment = enrollment),
    by = c("ncessch", "sch_yr_end")
  )

## Join to block groups ----
candidates <- serving |>
  inner_join(grade_schools, by = c("leaid", "grade", "sch_yr_end"),
             relationship = "many-to-many") |>
  add_centroid_distance(bg_centroids, CRS_WORK) |>
  group_by(bg_id, grade, sch_yr_end) |>
  mutate(n_candidates = n()) |>
  ungroup() |>
  # Defacto: only one school offers the grade in the district
  mutate(defacto = n_candidates == 1) |>
  select(bg_id, grade, age, sch_yr_end, boundary_year, leaid, ncessch,
         pct_bg_area, overlap_flag, district_fallback, grade_enrollment,
         school_enrollment, latitude, longitude, dist_m, n_candidates,
         defacto)

## ===============================================
#' Checks ----
## ===============================================

stopifnot(
  !anyDuplicated(candidates[c("bg_id", "grade", "sch_yr_end", "ncessch")]),
  nrow(distinct(candidates, bg_id, grade, sch_yr_end)) == nrow(serving)
)

candidates_summary <- candidates |>
  distinct(bg_id, grade, sch_yr_end, n_candidates, defacto,
           district_fallback, overlap_flag) |>
  group_by(sch_yr_end) |>
  summarize(
    n_bg_grades = n(),
    median_candidates = median(n_candidates),
    max_candidates = max(n_candidates),
    pct_defacto = 100 * mean(defacto),
    pct_fallback = 100 * mean(district_fallback),
    .groups = "drop"
  ) |>
  left_join(
    candidates |>
      group_by(sch_yr_end) |>
      summarize(
        pct_no_distance = 100 * mean(is.na(dist_m)),
        median_dist_m = median(dist_m, na.rm = TRUE),
        p95_dist_m = quantile(dist_m, 0.95, na.rm = TRUE)
      ),
    by = "sch_yr_end"
  )

print(candidates_summary, n = Inf, width = Inf)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_dataset(candidates, here("data", "candidates"),
              partitioning = "sch_yr_end", format = "parquet")
write_csv(candidates_summary,
          here("results", "data_prep", "school_crosswalks", "candidates_summary.csv"))
