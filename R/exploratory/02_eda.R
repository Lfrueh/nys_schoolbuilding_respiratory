#' Exploratory analysis of the building quality (BCS) variables: how the four
#' school assignment methods compare, where the variables are on the map, how
#' they relate to the environmental exposures and to respiratory case counts.
#' Run after 01_build_analytic_dataset.R (both datasets). Needs the encrypted
#' drive mounted. Written to be run section by section; not yet run.
#' Output: figures and tables in results/analytic/eda_bcs/.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(arrow)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(patchwork)
library(scales)
library(readr)
library(sf)
library(lubridate)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
ANALYTIC_BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
EXPOSURE_PATH <- file.path(LF_PATH, "env-exposures", "maxlag_14")
BCS_VARS_PATH <- here("data", "analytic_vars")

OUT_DIR <- here("results", "analytic", "eda_bcs")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")

# 0/1 flags (shares for the weighted-average methods) and the two counts (0-4,
# means for the weighted-average methods). HVAC variables and building age are
# not used for now.
BQ_VARS <- c("leaks_classroom", "leaks_other", "leaks_roof_active",
             "leaks_foundation", "water_intrusion_any", "mold_water_damage",
             "moisture_poor", "intake_hazard_any", "intakes_blocked",
             "dampers_not_working", "duct_debris", "intake_debris",
             "ventilation_poor_adj")
COUNT_VARS <- c("count_water_intrusion", "count_ventilation_faults")
ALL_VARS <- c(BQ_VARS, COUNT_VARS)

# Years for the descriptive sections (one per survey wave), and the year and
# age shown on maps and in the method comparison (age 5 = K)
EDA_YEARS <- c(2008, 2012, 2018)
FOCUS_YEAR <- 2012
FOCUS_AGE <- 10

theme_set(theme_minimal(base_size = 10))
save_plot <- \(p, name, w = 9, h = 5) {
  ggsave(file.path(OUT_DIR, name), p, width = w, height = h, dpi = 150)
}

## ===============================================
#' Imports ----
## ===============================================

# Building quality cells (block group x age x school year) of every method
cells <- map(METHODS, \(m) {
  open_dataset(file.path(BCS_VARS_PATH, m)) |>
    filter(sch_yr_end %in% EDA_YEARS) |>
    collect() |>
    mutate(method = m)
}) |>
  list_rbind()

# 2010 block group boundaries (simplified: maps do not need the detail) and
# 2010 population
bgs <- readRDS(here("data", "shape", "bg2010_ny.rds")) |>
  st_simplify(dTolerance = 200)
bg_pop <- readRDS(here("data", "geography", "bg_centroids_2010.rds")) |>
  st_drop_geometry() |>
  select(bg_id, population)

## ===============================================
#' 1. Coverage and fill ----
## ===============================================

# Share of cells with a value, by method ----
# After filling and campus links, how many block group-age-years still have no
# value, and how much of what they have was filled from another wave
coverage <- cells |>
  pivot_longer(all_of(ALL_VARS), names_to = "var", values_to = "value") |>
  summarise(
    pct_missing = 100 * mean(is.na(value)),
    .by = c(method, sch_yr_end, var)
  )

filled_share <- map(ALL_VARS, \(v) {
  cells |>
    summarise(
      var = v,
      pct_filled = 100 * mean(.data[[paste0(v, "_filled")]] > 0, na.rm = TRUE),
      .by = c(method, sch_yr_end)
    )
}) |>
  list_rbind()

write_csv(coverage, file.path(OUT_DIR, "coverage_missing.csv"))
write_csv(filled_share, file.path(OUT_DIR, "coverage_filled.csv"))

p_cov <- ggplot(coverage, aes(var, pct_missing, fill = method)) +
  geom_col(position = "dodge") +
  facet_wrap(~sch_yr_end) +
  coord_flip() +
  labs(x = NULL, y = "% of cells with no value", fill = "Method")
save_plot(p_cov, "01_coverage_missing.png")

# Distributions ----
# Methods A and B give shares between 0 and 1 (weighted over schools); C and D
# give one school's value, so mostly 0 or 1
p_dist <- cells |>
  filter(sch_yr_end == FOCUS_YEAR) |>
  pivot_longer(all_of(BQ_VARS), names_to = "var", values_to = "value") |>
  ggplot(aes(value, fill = method)) +
  geom_histogram(bins = 20, position = "identity", alpha = 0.5) +
  facet_grid(var ~ method, scales = "free_y") +
  guides(fill = "none") +
  labs(x = "Value in the block group cell", y = "Cells")
save_plot(p_dist, "02_distributions.png", w = 11, h = 12)

## ===============================================
#' 2. Comparing the assignment methods ----
## ===============================================

# Agreement between methods ----
# For the focus year, every pair of methods: rank correlation, mean absolute
# difference, and (for flags) how often the two put the cell on the same side of
# 0.5
focus <- cells |>
  filter(sch_yr_end == FOCUS_YEAR) |>
  select(bg_id, grade, method, all_of(ALL_VARS)) |>
  pivot_wider(names_from = method, values_from = all_of(ALL_VARS),
              names_sep = "__")

method_pairs <- combn(METHODS, 2, simplify = FALSE)

compare_methods <- map(ALL_VARS, \(v) {
  map(method_pairs, \(p) {
    a <- focus[[paste0(v, "__", p[1])]]
    b <- focus[[paste0(v, "__", p[2])]]
    ok <- !is.na(a) & !is.na(b)
    tibble(
      var = v, method_1 = p[1], method_2 = p[2], n = sum(ok),
      spearman = suppressWarnings(cor(a[ok], b[ok], method = "spearman")),
      mean_abs_diff = mean(abs(a[ok] - b[ok])),
      pct_same_class = if (v %in% COUNT_VARS) NA_real_ else
        100 * mean((a[ok] >= 0.5) == (b[ok] >= 0.5))
    )
  }) |>
    list_rbind()
}) |>
  list_rbind()

write_csv(compare_methods, file.path(OUT_DIR, "method_agreement.csv"))

p_agree <- compare_methods |>
  mutate(pair = paste(method_1, "vs", method_2)) |>
  ggplot(aes(pair, var, fill = spearman)) +
  geom_tile() +
  geom_text(aes(label = round(spearman, 2)), size = 3) +
  scale_fill_viridis_c(limits = c(0, 1), na.value = "grey85") +
  labs(x = NULL, y = NULL, fill = "Spearman") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p_agree, "03_method_agreement.png", w = 10, h = 5)

# Weighted average against nearest school ----
# The two extremes: a district-style weighted average (A) against one school (C)
p_ac <- focus |>
  select(bg_id, grade, ends_with("__A"), ends_with("__C")) |>
  pivot_longer(-c(bg_id, grade),
               names_to = c("var", "method"), names_sep = "__") |>
  pivot_wider(names_from = method, values_from = value) |>
  filter(var %in% BQ_VARS) |>
  ggplot(aes(A, C)) +
  geom_bin2d(bins = 25) +
  scale_fill_viridis_c(trans = "log10") +
  facet_wrap(~var) +
  labs(x = "Method A (weighted average)", y = "Method C (nearest school)")
save_plot(p_ac, "04_method_A_vs_C.png", w = 10, h = 8)

## ===============================================
#' 3. Maps ----
## ===============================================

# Block group maps for the focus year and age ----
# Method A (smooth, district-like) against C (one school per block group).
# Block groups with no value stay grey.
MAP_VARS <- c("water_intrusion_any", "moisture_poor", "ventilation_poor_adj",
              "count_ventilation_faults")

map_data <- cells |>
  filter(sch_yr_end == FOCUS_YEAR, age == FOCUS_AGE, method %in% c("A", "C"))

walk(MAP_VARS, \(v) {
  d <- bgs |>
    left_join(select(map_data, bg_id, method, value = all_of(v)), by = "bg_id")
  p <- ggplot(d) +
    geom_sf(aes(fill = value), colour = NA) +
    facet_wrap(~method) +
    scale_fill_viridis_c(option = "magma", direction = -1, na.value = "grey85") +
    labs(fill = v, title = paste(v, "- school year", FOCUS_YEAR, "age", FOCUS_AGE)) +
    theme_void()
  save_plot(p, paste0("05_map_", v, ".png"), w = 11, h = 6)
})

# Where do the methods differ most? ----
# Absolute difference between A and C, by block group, for each flag
diff_data <- focus |>
  filter(.data[["grade"]] == FOCUS_AGE - 5) |>
  select(bg_id, ends_with("__A"), ends_with("__C")) |>
  pivot_longer(-bg_id, names_to = c("var", "method"), names_sep = "__") |>
  pivot_wider(names_from = method, values_from = value) |>
  filter(var %in% BQ_VARS) |>
  mutate(abs_diff = abs(A - C))

p_diff <- bgs |>
  inner_join(diff_data, by = "bg_id") |>
  ggplot() +
  geom_sf(aes(fill = abs_diff), colour = NA) +
  facet_wrap(~var) +
  scale_fill_viridis_c(option = "magma", direction = -1, na.value = "grey85") +
  labs(fill = "|A - C|") +
  theme_void()
save_plot(p_diff, "06_map_method_difference.png", w = 12, h = 8)

## ===============================================
#' 4. Building quality and the environmental exposures ----
## ===============================================

# Block group-year exposure means ----
# One value per block group and year from the per-exposure files (read as an
# Arrow query; only the small summary is collected): annual mean PM2.5, summer
# (June-August) mean of the daily maximum heat index, winter (December-February)
# mean of the daily minimum temperature
bg_mean <- \(expo, col, months = 1:12) {
  open_dataset(file.path(EXPOSURE_PATH, expo)) |>
    filter(year %in% EDA_YEARS, month %in% months) |>
    group_by(block_group, year) |>
    summarize(value = mean(.data[[col]], na.rm = TRUE)) |>
    collect() |>
    transmute(bg_id = as.character(block_group), sch_yr_end = year, value)
}

bg_expo <- bind_rows(
  mutate(bg_mean("pm25", "pm25_lag0"), exposure = "PM2.5, annual mean"),
  mutate(bg_mean("heatindex_max", "heatindex_max_lag0", 6:8),
         exposure = "Heat index max, summer mean"),
  mutate(bg_mean("temp_min", "temp_min_lag0", c(12, 1, 2)),
         exposure = "Minimum temperature, winter mean")
)

# Relating them ----
# Building quality averaged over the ages in each block group and year, for the
# two extreme methods. Descriptive only: both exposures and school buildings
# differ by urban and rural, so a correlation here is not an effect.
bg_bq <- cells |>
  filter(method %in% c("A", "C")) |>
  summarise(across(all_of(ALL_VARS), \(x) mean(x, na.rm = TRUE)),
            .by = c(bg_id, sch_yr_end, method))

bq_expo <- inner_join(bg_bq, bg_expo, by = c("bg_id", "sch_yr_end"),
                      relationship = "many-to-many")

expo_cor <- bq_expo |>
  pivot_longer(all_of(ALL_VARS), names_to = "var", values_to = "bq") |>
  summarise(
    n = sum(!is.na(bq) & !is.na(value)),
    spearman = suppressWarnings(cor(bq, value, method = "spearman",
                                    use = "complete.obs")),
    .by = c(method, exposure, var)
  )
write_csv(expo_cor, file.path(OUT_DIR, "bq_exposure_correlation.csv"))

# Mean exposure by quartile of each building quality variable
p_expo <- bq_expo |>
  filter(sch_yr_end == FOCUS_YEAR) |>
  pivot_longer(all_of(BQ_VARS), names_to = "var", values_to = "bq") |>
  filter(!is.na(bq)) |>
  mutate(bq_group = ntile(bq, 4), .by = c(method, var)) |>
  summarise(mean_exposure = mean(value, na.rm = TRUE),
            se = sd(value, na.rm = TRUE) / sqrt(n()),
            .by = c(method, exposure, var, bq_group)) |>
  ggplot(aes(bq_group, mean_exposure, colour = method)) +
  geom_pointrange(aes(ymin = mean_exposure - 2 * se, ymax = mean_exposure + 2 * se)) +
  facet_grid(exposure ~ var, scales = "free_y") +
  labs(x = "Quartile of the building quality variable (4 = highest)",
       y = "Mean exposure", colour = "Method")
save_plot(p_expo, "07_exposure_by_bq_quartile.png", w = 14, h = 8)

## ===============================================
#' 5. Building quality and respiratory case counts ----
## ===============================================

# Cases by year, type and age ----
# The case rows are the same under every method, so method C is used for counts
cases <- open_dataset(ANALYTIC_BCS_PATH) |>
  filter(bcs_method == "C", case == 1, year %in% EDA_YEARS)

case_counts <- cases |>
  count(year, resp_icd_cat, age_cat, month = month(case_date)) |>
  collect()
write_csv(case_counts, file.path(OUT_DIR, "case_counts.csv"))

p_season <- case_counts |>
  summarise(n = sum(n), .by = c(year, resp_icd_cat, month)) |>
  ggplot(aes(month, n, colour = factor(year))) +
  geom_line() +
  facet_wrap(~resp_icd_cat, scales = "free_y") +
  scale_x_continuous(breaks = 1:12) +
  labs(x = "Month", y = "Cases", colour = "Year")
save_plot(p_season, "08_case_seasonality.png", w = 10, h = 4)

# Crude case rates by building quality ----
# Cases per 1,000 residents (2010 block group population; not age-specific) for
# block groups grouped by the case-weighted mean of each building quality
# variable. Descriptive: rural-urban differences are not adjusted for.
bq_cases <- map(c("A", "C"), \(m) {
  open_dataset(ANALYTIC_BCS_PATH) |>
    filter(bcs_method == m, case == 1, year %in% EDA_YEARS) |>
    select(bg_id, year, resp_icd_cat, all_of(BQ_VARS)) |>
    collect() |>
    pivot_longer(all_of(BQ_VARS), names_to = "var", values_to = "bq") |>
    summarise(n_cases = n(), bq = mean(bq, na.rm = TRUE),
              .by = c(bg_id, year, resp_icd_cat, var)) |>
    mutate(method = m)
}) |>
  list_rbind() |>
  left_join(bg_pop, by = "bg_id") |>
  mutate(rate_per_1000 = 1000 * n_cases / population)

rate_by_bq <- bq_cases |>
  filter(!is.na(bq), population > 0) |>
  mutate(bq_group = ntile(bq, 3), .by = c(method, var, resp_icd_cat)) |>
  summarise(mean_rate = mean(rate_per_1000), n_bgs = n(),
            .by = c(method, var, resp_icd_cat, bq_group))
write_csv(rate_by_bq, file.path(OUT_DIR, "crude_rate_by_bq.csv"))

p_rate <- ggplot(rate_by_bq, aes(bq_group, mean_rate, colour = method)) +
  geom_line() + geom_point() +
  facet_grid(resp_icd_cat ~ var, scales = "free_y") +
  scale_x_continuous(breaks = 1:3, labels = c("low", "mid", "high")) +
  labs(x = "Tertile of building quality variable (high = worse)",
       y = "Mean cases per 1,000 residents per block group-year", colour = "Method")
save_plot(p_rate, "09_crude_rate_by_bq.png", w = 14, h = 7)
