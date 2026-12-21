#' Build the candidate schools of every non-NYC block group x grade x school
#' year: the schools of the serving district that enroll the grade, with
#' distance to the BG population-weighted centroid. Shared input of all four
#' assignment methods.
#' Run after 00_get_federal_school_data.R, 01_prep_geography.R and 02_assign_districts.R.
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
library(ggplot2)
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

# Fallback to the next district ----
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

# Schools that enroll the grade ----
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

# Join to block groups ----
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
#' Summaries ----
## ===============================================

source(here::here("R", "00_helper_functions", "weights.R"))  # grade_level()

SUMMARY_YEARS <- c(2006, 2010, 2015, 2020)  # school years (year they end)

# One row per bg x grade x year; n_candidates repeats across a cell's schools
cells <- candidates |>
  filter(sch_yr_end %in% SUMMARY_YEARS) |>
  distinct(sch_yr_end, bg_id, grade, n_candidates) |>
  mutate(level = factor(grade_level(grade), c("elementary", "middle", "high")))

cells |>
  mutate(
    n_cand_cat = cut(n_candidates, c(0, 1, 2, 3, 4, Inf),
                     labels = c("1", "2", "3", "4", "5+")),
    sch_yr_end = factor(sch_yr_end)
  ) |>
  count(sch_yr_end, grade, n_cand_cat) |>
  ggplot(aes(factor(grade), n, fill = n_cand_cat)) +
  geom_col(position = "fill") +
  facet_wrap(~sch_yr_end) +
  scale_y_continuous(labels = scales::label_percent()) +
  scale_fill_viridis_d(option = "mako", direction = -1, end = 0.9) +
  labs(x = "Grade (0 = kindergarten)",
       y = "Share of block groups",
       fill = "Candidate\nschools") +
  theme_minimal()


## By locale and open enrollment ----
# Neither is defined at the block group level, so each cell takes the locale of
# its nearest candidate school (locale is recorded per school) and the open
# enrollment status of its serving district (recorded per district and year)
school_locale <- readRDS(here("data", "ccd", "ccd_school_covariates.rds")) |>
  select(ncessch, sch_yr_end, locale_group)

district_oe <- readRDS(here("data", "ccd", "district_open_enrollment.rds")) |>
  select(leaid, sch_yr_end, open_enrollment)

cells_by <- candidates |>
  filter(sch_yr_end %in% SUMMARY_YEARS) |>
  left_join(school_locale, by = c("ncessch", "sch_yr_end")) |>
  slice_min(dist_m, n = 1, with_ties = FALSE,
            by = c(sch_yr_end, bg_id, grade)) |>
  select(sch_yr_end, bg_id, grade, leaid, n_candidates, locale_group) |>
  left_join(district_oe, by = c("leaid", "sch_yr_end")) |>
  mutate(
    locale_group = factor(coalesce(locale_group, "unknown"),
                          c("city", "suburb", "town", "rural", "unknown")),
    open_enrollment = factor(
      coalesce(open_enrollment, "unknown"),
      levels = c("Y", "N", "unknown"),
      labels = c("School choice", "No school choice",
                 "School choice status unknown")
    ),
    level = factor(grade_level(grade), c("elementary", "middle", "high")),
    n_cand_cat = cut(n_candidates, c(0, 1, 2, 3, 4, Inf),
                     labels = c("1", "2", "3", "4", "5+"))
  )

## Plot: distribution of n candidates by grade ----
# Distribution rather than median/IQR, since counts are small whole numbers.
# One school year (2015) to keep the panels readable.
PLOT_YEAR <- 2015

n_cand_fill <- list(
  scale_fill_viridis_d(option = "mako", direction = -1, end = 0.9),
  scale_y_continuous(labels = scales::label_percent()),
  labs(x = "Grade (0 = kindergarten)", y = "Share of block groups",
       fill = "Candidate\nschools"),
  theme_minimal()
)

# By locale (2 x 2)
cells_by |>
  filter(sch_yr_end == PLOT_YEAR) |>
  count(locale_group, grade, n_cand_cat) |>
  ggplot(aes(factor(grade), n, fill = n_cand_cat)) +
  geom_col(position = "fill") +
  facet_wrap(~locale_group, ncol = 2) +
  n_cand_fill

# By open enrollment
cells_by |>
  filter(sch_yr_end == PLOT_YEAR) |>
  count(open_enrollment, grade, n_cand_cat) |>
  ggplot(aes(factor(grade), n, fill = n_cand_cat)) +
  geom_col(position = "fill") +
  facet_wrap(~open_enrollment, ncol = 2) +
  n_cand_fill

## ===============================================
#' Exports ----
## ===============================================




dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_dataset(candidates, here("data", "candidates"),
              partitioning = "sch_yr_end", format = "parquet")
write_csv(candidates_summary,
          here("results", "data_prep", "school_crosswalks", "candidates_summary.csv"))
