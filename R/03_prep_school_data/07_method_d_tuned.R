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
library(ggplot2)
library(here)

source(here("R", "00_helper_functions", "weights.R"))

SABS_YEAR <- 2014

# Only the ratio alpha / beta changes which school wins (scaling both leaves
# the ranking alone), so alpha stays at 1 and beta is tuned. Large beta
# approaches method C (nearest school); beta = 0 is "largest school".
BETA_GRID <- c(0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 7, 8, 9, 10)

# "global" = one beta for all grades; "level" = one beta each for
# elementary, middle and high school. Both are reported either way.
TUNE_BY <- "global"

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

# No train / test split: beta is a single number picked from a short grid, so
# there is little room to overfit 18,000 cells

# Seed ----
# pick_top_school() breaks exact ties between candidate schools at random. Seeding
# once here, before the first draw (tuning and the all-years assignment below),
# makes the crosswalk the same on every run of this script. If no cell has a tie
# the seed changes nothing.
set.seed(20260414)

## ===============================================
#' Tuning ----
## ===============================================

# Accuracy over the beta grid ----
# Accuracy = share of cells where the chosen school is the SABS school
accuracy_for_beta <- function(beta) {
  pick_top_school(cand_val, alpha = 1, beta = beta) |>
    inner_join(truth, by = c("bg_id", "grade")) |>
    group_by(level) |>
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
        summarize(accuracy = mean(ncessch == truth_ncessch), n = n()) |>
        mutate(level = "all", beta = beta)
    }) |>
      list_rbind()
  )

# Choose beta ----
best <- tuning |>
  group_by(level) |>
  slice_max(accuracy, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(level, best_beta = beta, accuracy, n)
print(best)
print(tuning |> filter(level == "all"), n = Inf)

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

# One row per beta: % agreement with SABS, all grades and by level
beta_table <- tuning |>
  mutate(pct_agreement = round(100 * accuracy, 1)) |>
  select(beta, level, pct_agreement) |>
  tidyr::pivot_wider(names_from = level, values_from = pct_agreement,
                     names_prefix = "pct_agreement_") |>
  left_join(tuning |> filter(level == "all") |> select(beta, n_cells = n),
            by = "beta") |>
  relocate(pct_agreement_all, .after = beta)
print(beta_table)
write_csv(beta_table, here("results", "data_prep", "school_crosswalks", "method_d_beta_table.csv"))

# Agreement by beta: bold line = all grades, thin lines = by level. The grid is
# uneven (steps of 0.5, then 2 and 5), so breaks sit on the grid values rather
# than on a regular axis, and the chosen beta is marked.
beta_plot <- tuning |>
  mutate(level = factor(level, c("all", "elementary", "middle", "high"))) |>
  ggplot(aes(beta, 100 * accuracy, color = level, linewidth = level == "all")) +
  geom_line() +
  geom_point(size = 1.5) +
  geom_vline(xintercept = chosen$beta[1], linetype = "dashed", color = "grey40") +
  scale_x_continuous(breaks = seq(0, 10, 1)) +
  scale_linewidth_manual(values = c(`TRUE` = 1.2, `FALSE` = 0.5), guide = "none") +
  labs(x = "b (distance scaling paramter)", y = "% agreement with SABS", color = "School level",
       caption = "Dashed line = chosen beta") +
  theme_minimal()
print(beta_plot)

ggsave(here("results", "data_prep", "school_crosswalks", "method_d_beta_agreement.png"),
       beta_plot, width = 7, height = 4.5, dpi = 300, bg = "white")
write_csv(summaries, here("results", "data_prep", "school_crosswalks", "method_d_summary.csv"))
