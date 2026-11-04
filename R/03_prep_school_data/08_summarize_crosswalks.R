#' Compare the four crosswalks and check them: same block group-grade-year
#' cells in every method, weights sum to 1, how often the methods pick the
#' same school, and how far the assigned schools are.
#' Run after 04, 05 and 07.
#' Output: results/data_prep/school_crosswalks/crosswalk_coverage.csv,
#' crosswalk_agreement.csv and crosswalk_distance.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(tidyr)
library(arrow)
library(readr)
library(here)

METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")

## ===============================================
#' Imports ----
## ===============================================

crosswalks <- map(METHODS, \(m) open_dataset(here("data", "crosswalks", m))) |>
  set_names(METHODS)
years <- sort(unique(collect(select(crosswalks$C, sch_yr_end))$sch_yr_end))

# Header 1 ----
## Helpers ----
# Highest-weight school of each cell; for C and D this is the only school
top_school <- function(x) {
  x |>
    group_by(bg_id, grade) |>
    slice_max(weight, n = 1, with_ties = FALSE) |>
    ungroup() |>
    select(bg_id, grade, ncessch)
}

## ===============================================
#' Per year checks ----
## ===============================================

results <- map(years, \(y) {
  per_method <- map(METHODS, \(m) {
    crosswalks[[m]] |> filter(sch_yr_end == y) |> collect()
  }) |>
    set_names(METHODS)

  # Header 1 ----
  ## Coverage ----
  coverage <- imap(per_method, \(x, m) {
    cells <- x |>
      group_by(bg_id, grade) |>
      summarize(total = sum(weight), n_schools = n(), .groups = "drop")
    tibble(
      method = m, sch_yr_end = y, n_cells = nrow(cells),
      weights_sum_to_1 = all(abs(cells$total - 1) < 1e-9),
      pct_cells_multi_school = 100 * mean(cells$n_schools > 1)
    )
  }) |>
    list_rbind()

  # Every method must cover exactly the same cells
  keys <- map(per_method, \(x) distinct(x, bg_id, grade))
  stopifnot(all(map_lgl(keys, \(k) nrow(anti_join(k, keys$C,
                                                  by = c("bg_id", "grade"))) == 0)))

  ## Agreement ----
  # Only cells with a real choice (more than one candidate school)
  choice_cells <- per_method$C |>
    filter(!defacto) |>
    distinct(bg_id, grade)
  tops <- map(per_method, \(x) {
    top_school(semi_join(x, choice_cells, by = c("bg_id", "grade")))
  })
  agreement <- expand_grid(m1 = METHODS, m2 = METHODS) |>
    filter(m1 < m2) |>
    mutate(
      sch_yr_end = y, n_cells = nrow(choice_cells),
      pct_same_top_school = map2_dbl(m1, m2, \(a, b) {
        100 * mean(inner_join(tops[[a]], tops[[b]],
                              by = c("bg_id", "grade"))$ncessch.x ==
                     inner_join(tops[[a]], tops[[b]],
                                by = c("bg_id", "grade"))$ncessch.y)
      })
    )

  ## Distance ----
  # Weight-averaged distance from the BG centroid to the assigned school(s)
  distance <- imap(per_method, \(x, m) {
    x |>
      group_by(bg_id, grade) |>
      summarize(dist_m = sum(weight * dist_m), .groups = "drop") |>
      summarize(method = m, sch_yr_end = y, mean_dist_m = mean(dist_m),
                median_dist_m = median(dist_m), p95_dist_m = quantile(dist_m, 0.95))
  }) |>
    list_rbind()

  list(coverage = coverage, agreement = agreement, distance = distance)
})

coverage <- map(results, "coverage") |> list_rbind()
agreement <- map(results, "agreement") |> list_rbind()
distance <- map(results, "distance") |> list_rbind()

## ===============================================
#' Checks ----
## ===============================================

stopifnot(all(coverage$weights_sum_to_1))

agreement |>
  group_by(m1, m2) |>
  summarize(pct_same_top_school = mean(pct_same_top_school), .groups = "drop") |>
  print(n = Inf)

distance |>
  group_by(method) |>
  summarize(across(c(mean_dist_m, median_dist_m, p95_dist_m), mean)) |>
  print()

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_csv(coverage, here("results", "data_prep", "school_crosswalks", "crosswalk_coverage.csv"))
write_csv(agreement, here("results", "data_prep", "school_crosswalks", "crosswalk_agreement.csv"))
write_csv(distance, here("results", "data_prep", "school_crosswalks", "crosswalk_distance.csv"))
