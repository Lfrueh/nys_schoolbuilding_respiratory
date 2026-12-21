#' Plots and tables that describe how confidently block group-grade-years are
#' tied to a district (overlap flag) and how many candidate schools they have.
#' Run after 02_assign_districts.R and 03_build_candidates.R.
#' Output: results/data_prep/school_crosswalks/ (png + csv).
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(arrow)
library(readr)
library(here)

source(here("R", "00_helper_functions", "weights.R"))        # grade_level()
source(here("R", "00_helper_functions", "visualization.R"))  # theme_pub(), save_plot()

OUT_DIR <- here("results", "data_prep", "school_crosswalks")

# Study period is school years 2005-2019 (the years they end). Single years
# are spread across the period so any trend over time would show.
STUDY_YEARS <- 2005:2019
SHOWN_YEARS <- c(2006, 2010, 2015, 2019)

FLAG_LEVELS <- c("Excellent", "Good", "Fair", "Poor")
# Ordered light-to-dark so "Poor" stands out; viridis is colorblind-safe
flag_fill <- scale_fill_viridis_d(option = "mako", direction = -1, end = 0.9)

## ===============================================
#' Imports ----
## ===============================================

# One row per block group x grade x year: the primary district's flag
bg_grade_district <- readRDS(here("data", "geography", "bg_grade_district.rds")) |>
  filter(is_primary, sch_yr_end %in% STUDY_YEARS) |>
  distinct(bg_id, grade, sch_yr_end, overlap_flag)

school_locale <- readRDS(here("data", "ccd", "ccd_school_covariates.rds")) |>
  select(ncessch, sch_yr_end, locale_group)

## ===============================================
#' District assignment confidence ----
## ===============================================

flag_prop <- function(d, ...) {
  d |>
    count(..., overlap_flag) |>
    mutate(pct = 100 * n / sum(n), .by = c(...)) |>
    mutate(overlap_flag = factor(overlap_flag, FLAG_LEVELS))
}

# Overall and by year ----
flag_by_year <- flag_prop(bg_grade_district, sch_yr_end)

p_flag_year <- ggplot(flag_by_year,
                      aes(factor(sch_yr_end), pct, fill = overlap_flag)) +
  geom_col() +
  flag_fill +
  labs(x = "School year (ending)", y = "% of block group-grades") +
  theme_pub()

# By grade, pooled over all study years ----
# Pooling averages over years by weighting each block group-grade-year equally;
# the per-year panels below show whether pooling hides anything.
flag_by_grade <- flag_prop(bg_grade_district, grade)

p_flag_grade <- ggplot(flag_by_grade,
                       aes(factor(grade), pct, fill = overlap_flag)) +
  geom_col() +
  flag_fill +
  labs(x = "Grade (0 = kindergarten)", y = "% of block group-years") +
  theme_pub()

# By grade, selected years ----
flag_by_grade_year <- bg_grade_district |>
  filter(sch_yr_end %in% SHOWN_YEARS) |>
  flag_prop(sch_yr_end, grade)

p_flag_grade_year <- ggplot(flag_by_grade_year,
                            aes(factor(grade), pct, fill = overlap_flag)) +
  geom_col() +
  facet_wrap(~sch_yr_end, ncol = 2) +
  flag_fill +
  labs(x = "Grade (0 = kindergarten)", y = "% of block groups") +
  theme_pub()

## ===============================================
#' Candidate schools per block group-grade-year ----
## ===============================================

# Locale ----
# Not defined for block groups, so each cell takes the locale of its nearest
# candidate school (CCD records locale per school).
cells <- open_dataset(here("data", "candidates")) |>
  filter(sch_yr_end %in% SHOWN_YEARS) |>
  select(sch_yr_end, bg_id, grade, ncessch, dist_m, n_candidates) |>
  collect() |>
  slice_min(dist_m, n = 1, with_ties = FALSE,
            by = c(sch_yr_end, bg_id, grade)) |>
  left_join(school_locale, by = c("ncessch", "sch_yr_end")) |>
  mutate(
    locale = factor(coalesce(locale_group, "unknown"),
                    c("city", "suburb", "town", "rural", "unknown")),
    level = factor(grade_level(grade), c("elementary", "middle", "high")),
    n_cand_cat = cut(n_candidates, c(0, 1, 2, 3, 4, Inf),
                     labels = c("1", "2", "3", "4", "5+"))
  )

# Table: distribution by locale x level ----
n_cand_table <- cells |>
  summarize(
    n_cells = n(),
    pct_1 = 100 * mean(n_candidates == 1),
    pct_2 = 100 * mean(n_candidates == 2),
    pct_3 = 100 * mean(n_candidates == 3),
    pct_4 = 100 * mean(n_candidates == 4),
    pct_5plus = 100 * mean(n_candidates >= 5),
    median = median(n_candidates),
    mean = mean(n_candidates),
    p90 = quantile(n_candidates, 0.9),
    max = max(n_candidates),
    .by = c(sch_yr_end, locale, level)
  ) |>
  arrange(sch_yr_end, locale, level) |>
  mutate(across(where(is.double), \(x) round(x, 1)))

# Figures ----
n_cand_fill <- scale_fill_viridis_d(option = "mako", direction = -1, end = 0.9)

# 2015 only to keep panels readable; table has all shown years
PLOT_YEAR <- 2015
cells_plot <- filter(cells, sch_yr_end == PLOT_YEAR, locale != "unknown")

p_ncand_summary <- cells_plot |>
  count(locale, level, n_cand_cat) |>
  ggplot(aes(level, n, fill = n_cand_cat)) +
  geom_col(position = "fill") +
  facet_wrap(~locale, nrow = 1) +
  scale_y_continuous(labels = scales::label_percent()) +
  n_cand_fill +
  labs(x = NULL, y = "Share of block group-grades", fill = "Candidate\nschools") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

p_ncand_grade <- cells_plot |>
  count(locale, grade, n_cand_cat) |>
  ggplot(aes(factor(grade), n, fill = n_cand_cat)) +
  geom_col(position = "fill") +
  facet_wrap(~locale, ncol = 2) +
  scale_y_continuous(labels = scales::label_percent()) +
  n_cand_fill +
  labs(x = "Grade (0 = kindergarten)", y = "Share of block groups",
       fill = "Candidate\nschools") +
  theme_pub()

## ===============================================
#' Largest single-district overlap per block group ----
## ===============================================

# Overlap depends only on the boundary file, so one value per block group x
# boundary year (not per grade). A bar near 100 means one district covers the
# block group almost entirely; bars further left mean it is split.
max_overlap <- readRDS(here("data", "geography", "bg_grade_district.rds")) |>
  summarize(max_pct = max(pct_bg_area), .by = c(bg_id, boundary_year))

# Cut points mirror the flag thresholds (50 / 75 / 95)
max_overlap_summary <- max_overlap |>
  summarize(
    n = n(),
    pct_over_95 = 100 * mean(max_pct > 95),
    pct_75_95 = 100 * mean(max_pct > 75 & max_pct <= 95),
    pct_50_75 = 100 * mean(max_pct > 50 & max_pct <= 75),
    pct_50_or_less = 100 * mean(max_pct <= 50),
    median = median(max_pct)
  ) |>
  mutate(across(where(is.double), \(x) round(x, 1)))

p_max_overlap <- ggplot(max_overlap, aes(max_pct)) +
  geom_histogram(binwidth = 2.5, boundary = 100, fill = "grey40",
                 colour = "white") +
  geom_vline(xintercept = c(50, 75, 95), linetype = "dashed",
             colour = "grey20", linewidth = 0.3) +
  scale_x_continuous(breaks = seq(0, 100, 25), limits = c(0, 102)) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "Largest share of block group area in a single district (%)",
       y = "Block group-boundary years") +
  theme_pub()

## ===============================================
#' Exports ----
## ===============================================

write_csv(flag_by_year, file.path(OUT_DIR, "district_flag_by_year.csv"))
write_csv(flag_by_grade, file.path(OUT_DIR, "district_flag_by_grade.csv"))
write_csv(flag_by_grade_year, file.path(OUT_DIR, "district_flag_by_grade_year.csv"))
write_csv(max_overlap_summary, file.path(OUT_DIR, "max_district_overlap_summary.csv"))
write_csv(n_cand_table, file.path(OUT_DIR, "n_candidates_by_locale_level.csv"))

save_plot(p_flag_year, "district_flag_by_year", OUT_DIR)
save_plot(p_flag_grade, "district_flag_by_grade", OUT_DIR)
save_plot(p_flag_grade_year, "district_flag_by_grade_year", OUT_DIR,
          width = 7, height = 6)
save_plot(p_ncand_summary, "n_candidates_by_locale_level", OUT_DIR, width = 7.5)
save_plot(p_ncand_grade, "n_candidates_by_locale_grade", OUT_DIR,
          width = 7, height = 6)
save_plot(p_max_overlap, "max_district_overlap_hist", OUT_DIR)
