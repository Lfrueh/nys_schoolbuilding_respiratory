#' Method D: one school per block group x grade x school year, chosen by
#' enrollment^alpha * (1 / distance)^beta with beta tuned so the choice best
#' reproduces the SABS 2013-14 attendance zones.
#' Run after 03_build_candidates.R and 06_validate_sabs.R.
#' Output: data/crosswalks/D/ (parquet, partitioned by sch_yr_end),
#' results/data_prep/school_crosswalks/method_d_tuning.csv and method_d_summary.csv.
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

SABS_YEAR <- 2014

# Only the ratio alpha / beta changes which school wins (scaling both leaves
# the ranking alone), so alpha stays at 1 and beta is tuned. Large beta
# approaches method C (nearest school); beta = 0 is "largest school".
BETA_GRID <- c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12)

# "global" = one beta for all grades; "level" = one beta each for
# elementary, middle and high school. Both are reported either way.
TUNE_BY <- "global"

# Share of districts held out to check that the tuning generalizes
TEST_SHARE <- 0.3
set.seed(20260413)

## ===============================================
#' Imports ----
## ===============================================

truth <- readRDS(here("data", "validation", "sabs_truth_2014.rds")) |>
  filter(usable_for_tuning) |>
  select(bg_id, grade, truth_ncessch)

candidates <- open_dataset(here("data", "candidates"))

cand_val <- candidates |>
  filter(sch_yr_end == SABS_YEAR) |>
  collect() |>
  select(-latitude, -longitude) |>
  semi_join(truth, by = c("bg_id", "grade")) |>
  mutate(level = grade_level(grade))

# Train / test split by district, so neighbouring BGs of one district never
# sit on both sides
districts <- distinct(cand_val, leaid)
test_ids <- slice_sample(districts, prop = TEST_SHARE)$leaid
cand_val <- mutate(cand_val, split = if_else(leaid %in% test_ids, "test",
                                             "train"))

## ===============================================
#' Tuning ----
## ===============================================

# Header 1 ----
## Accuracy over the beta grid ----
# Accuracy = share of cells where the chosen school is the SABS school
accuracy_for_beta <- function(beta) {
  pick_top_school(cand_val, alpha = 1, beta = beta) |>
    inner_join(truth, by = c("bg_id", "grade")) |>
    group_by(level, split) |>
    summarize(accuracy = mean(ncessch == truth_ncessch), n = n(),
              .groups = "drop") |>
    mutate(beta = beta)
}

tuning <- map(BETA_GRID, accuracy_for_beta) |>
  list_rbind() |>
  bind_rows(
    # All cells pooled, for the global choice
    pmap(list(BETA_GRID), \(beta) {
      pick_top_school(cand_val, alpha = 1, beta = beta) |>
        inner_join(truth, by = c("bg_id", "grade")) |>
        group_by(split) |>
        summarize(accuracy = mean(ncessch == truth_ncessch), n = n(),
                  .groups = "drop") |>
        mutate(level = "all", beta = beta)
    }) |>
      list_rbind()
  )

## Choose beta ----
# Picked on the training districts only
best <- tuning |>
  filter(split == "train") |>
  group_by(level) |>
  slice_max(accuracy, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(level, best_beta = beta, train_accuracy = accuracy)

best <- best |>
  left_join(
    tuning |> inner_join(best, by = "level") |>
      filter(split == "test", beta == best_beta) |>
      select(level, test_accuracy = accuracy),
    by = "level"
  )
print(best)
print(tuning |> filter(split == "test", level == "all"), n = Inf)

chosen <- if (TUNE_BY == "global") {
  tibble(level = c("elementary", "middle", "high"),
         beta = best$best_beta[best$level == "all"])
} else {
  best |> filter(level != "all") |> select(level, beta = best_beta)
}

## ===============================================
#' Assign all years ----
## ===============================================

years <- sort(unique(collect(select(candidates, sch_yr_end))$sch_yr_end))

summaries <- map(years, \(y) {
  cand_y <- candidates |>
    filter(sch_yr_end == y) |>
    collect() |>
    select(-latitude, -longitude) |>
    mutate(level = grade_level(grade))

  picked <- map2(chosen$level, chosen$beta, \(lv, b) {
    cand_y |>
      filter(level == lv) |>
      pick_top_school(alpha = 1, beta = b) |>
      mutate(method = "D", alpha = 1, beta = b)
  }) |>
    list_rbind()

  stopifnot(nrow(picked) == nrow(distinct(cand_y, bg_id, grade)))
  write_dataset(select(picked, -level, -score_share),
                here("data", "crosswalks", "D"),
                partitioning = "sch_yr_end", format = "parquet")

  picked |>
    summarize(sch_yr_end = y, n_cells = n(), pct_defacto = 100 * mean(defacto),
              median_dist_m = median(dist_m), p95_dist_m = quantile(dist_m, 0.95))
}) |>
  list_rbind()

print(summaries, n = Inf)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

write_csv(tuning, here("results", "data_prep", "school_crosswalks", "method_d_tuning.csv"))
write_csv(summaries, here("results", "data_prep", "school_crosswalks", "method_d_summary.csv"))
