#' Method C: assign each block group x grade x school year the single school
#' closest to the BG population-weighted centroid, so everyone in the BG gets
#' the same school.
#' Run after 03_build_candidates.R.
#' Output: data/crosswalks/C/ (parquet, partitioned by sch_yr_end) and
#' results/data_prep/school_crosswalks/method_c_summary.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(arrow)
library(readr)
library(here)

## ===============================================
#' Imports ----
## ===============================================

candidates <- open_dataset(here("data", "candidates"))
years <- sort(unique(collect(select(candidates, sch_yr_end))$sch_yr_end))

## ===============================================
#' Nearest school ----
## ===============================================

# Header 1 ----
## One year at a time ----
# Exact distance ties (same coordinates, e.g. schools on one campus) are
# broken at random: nothing in the data says which one a child attends, and
# any rule (enrollment, ID) would favor some schools systematically. The seed
# makes the draw reproducible; ties are counted below.
set.seed(20260413)
summaries <- map(years, \(y) {
  cand_y <- candidates |>
    filter(sch_yr_end == y) |>
    collect() |>
    select(-latitude, -longitude)
  stopifnot(!anyNA(cand_y$dist_m))

  nearest <- cand_y |>
    group_by(bg_id, grade, sch_yr_end) |>
    mutate(n_tied = sum(dist_m == min(dist_m)), tie_break = runif(n())) |>
    arrange(dist_m, tie_break, .by_group = TRUE) |>
    slice(1) |>
    ungroup() |>
    mutate(weight = 1, method = "C", alpha = NA_real_, beta = NA_real_)

  stopifnot(nrow(nearest) == nrow(distinct(cand_y, bg_id, grade)))

  write_dataset(select(nearest, -n_tied), here("data", "crosswalks", "C"),
                partitioning = "sch_yr_end", format = "parquet")

  ## Summaries ----
  nearest |>
    summarize(
      sch_yr_end = y, n_cells = n(),
      n_tied = sum(n_tied > 1),
      pct_defacto = 100 * mean(defacto),
      median_dist_m = median(dist_m),
      p95_dist_m = quantile(dist_m, 0.95),
      max_dist_m = max(dist_m)
    )
}) |>
  list_rbind()

## ===============================================
#' Checks ----
## ===============================================

print(summaries, n = Inf, width = Inf)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_csv(summaries, here("results", "data_prep", "school_crosswalks", "method_c_summary.csv"))
