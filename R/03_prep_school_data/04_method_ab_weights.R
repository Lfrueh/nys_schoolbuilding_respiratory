#' Methods A and B: school weights for every block group x grade x school
#' year, so a building-quality value can be averaged across the candidate
#' schools of the serving district.
#'   A: weight proportional to grade-level enrollment only (same for every
#'      BG of the district).
#'   B: enrollment^alpha * (1 / distance to BG centroid)^beta.
#' Run after 03_build_candidates.R.
#' Output: data/crosswalks/<method>/ (parquet, partitioned by sch_yr_end) and
#' results/data_prep/school_crosswalks/method_ab_summary.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(arrow)
library(readr)
library(here)

source(here("R", "00_helper_functions", "weights.R"))

# Method A is B with beta = 0. B starts at alpha = beta = 1, plus beta = 2 to
# penalize distance more strongly. Add rows here to try other values.
METHODS <- tribble(
  ~method,      ~alpha, ~beta,
  "A",           1,      0,
  "B_a1_b1",     1,      1,
  "B_a1_b2",     1,      2
)

## ===============================================
#' Imports ----
## ===============================================

candidates <- open_dataset(here("data", "candidates"))
years <- sort(unique(collect(select(candidates, sch_yr_end))$sch_yr_end))

## ===============================================
#' Weights ----
## ===============================================

# Header 1 ----
## One year at a time ----
# Per year keeps memory small; weights only depend on the cell itself.
summaries <- map(years, \(y) {
  cand_y <- candidates |>
    filter(sch_yr_end == y) |>
    collect() |>
    select(-latitude, -longitude)
  stopifnot(!anyNA(cand_y$dist_m), !anyNA(cand_y$grade_enrollment))

  pmap(METHODS, \(method, alpha, beta) {
    out <- weight_candidates(cand_y, alpha, beta)

    # Each cell's weights must sum to 1
    sums <- out |>
      group_by(bg_id, grade) |>
      summarize(total = sum(weight), .groups = "drop")
    stopifnot(all(abs(sums$total - 1) < 1e-9))

    write_dataset(
      mutate(out, method = method, alpha = alpha, beta = beta),
      here("data", "crosswalks", method),
      partitioning = "sch_yr_end", format = "parquet"
    )

    ## Summaries ----
    # Effective number of schools = 1 / sum(w^2); share of weight on the
    # nearest school shows how close B comes to method C
    out |>
      group_by(bg_id, grade) |>
      summarize(
        n_schools = n(),
        eff_n = 1 / sum(weight^2),
        w_nearest = weight[which.min(dist_m)],
        .groups = "drop"
      ) |>
      filter(n_schools > 1) |>
      summarize(
        method = method, sch_yr_end = y, n_cells_multi = n(),
        median_eff_n = median(eff_n), mean_w_nearest = mean(w_nearest)
      )
  }) |>
    list_rbind()
}) |>
  list_rbind()

## ===============================================
#' Checks ----
## ===============================================

summaries |>
  group_by(method) |>
  summarize(across(c(median_eff_n, mean_w_nearest), mean)) |>
  print()

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_csv(summaries, here("results", "data_prep", "school_crosswalks", "method_ab_summary.csv"))
