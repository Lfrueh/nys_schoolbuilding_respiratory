#' Create the final building quality variables for each block group x age x
#' school year, for each school assignment method (A, B, C, D). The BCS
#' building-years are turned into 0/1 flags, collapsed to schools, filled from
#' the school's other survey waves where missing, assigned to school years, and
#' averaged over the schools each method assigns to a block group. School
#' enrollment and classroom crowding (students per 1,000 classroom square feet)
#' are built the same way, but summed over a school's buildings.
#' Run after 04_method_ab_weights.R, 05_method_c_nearest.R and
#' 07_method_d_tuned.R. Needs bcs_building_year.rds from the
#' nysed_bcs_2005_2015 project (path below).
#' Output: data/analytic_vars/<method>/ (parquet, partitioned by sch_yr_end),
#' data/analytic_vars/school_year_values.rds and results/data_prep/
#' school_crosswalks/final_variable_*.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(arrow)
library(readr)
library(here)

source(here("R", "00_helper_functions", "bq_link.R"))

# The BCS building-year table is made in the sibling nysed_bcs_2005_2015
# project, expected next to this one. Change the path if it lives elsewhere.
BCS_PATH <- here("data", "bcs","bcs_building_year.rds")

# Building-school links from 02_identify_schools: other CCD schools on the same
# campus with overlapping grades. With USE_CAMPUS_LINKS, a school with no
# building of its own in a wave takes the values of its campus-linked
# building (campus_link = 1); set to FALSE to use own buildings only.
LINKS_PATH <- file.path(
  dirname(here()), "nysed_bcs_2005_2015", "02_identify_schools", "data_rds",
  "building_school_links.rds"
)
USE_CAMPUS_LINKS <- TRUE

# Variables carried forward (flags made in nysed_bcs_2005_2015)
# (the variable list in the supplement table; HVAC variables and building age
# are left out for now). Flags are 0/1 in a building and become shares when
# averaged over buildings and schools; the two counts (0 to 4) become means.
FLAG_VARS <- c(
  # Moisture
  "leaks_classroom", "leaks_other", "leaks_roof_active", "leaks_foundation",
  "water_intrusion_any", "count_water_intrusion", "mold_water_damage",
  "moisture_poor",
  # Ventilation / indoor air
  "intake_hazard_any", "intakes_blocked", "dampers_not_working",
  "duct_debris", "intake_debris", "count_ventilation_faults",
  "ventilation_poor_adj"
)
# School size and crowding, summed over the school's buildings (not averaged
# like the flags; see collapse_to_school()): registered students, and students
# per 1,000 classroom square feet
SIZE_VARS <- c("enrollment", "students_per_1000_sqft")
VARS <- c(FLAG_VARS, SIZE_VARS)

METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")
SCH_YR_ENDS <- 2005:2020

OUT_PATH <- here("data", "analytic_vars")
RESULTS_PATH <- here("results", "data_prep", "school_crosswalks")
dir.create(OUT_PATH, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_PATH, recursive = TRUE, showWarnings = FALSE)

## ===============================================
#' Imports ----
## ===============================================

bcs <- readRDS(BCS_PATH)
links <- readRDS(LINKS_PATH)

## ===============================================
#' Schools ----
## ===============================================

## Flags, school level, filled ----
# Building flags are collapsed to the school (gsf-weighted share of its
# buildings; campus-linked buildings only for schools with none of their own);
# enrollment and classroom crowding are summed over the buildings.
# A missing school value, or a school with no building in a wave, is then
# filled from the same school's nearest other wave. Many value gaps are in 2005
# (e.g. ventilation, where the 2005 form allowed "unable to determine"). Every
# variable keeps a _filled indicator, so filled values can be left out in a
# sensitivity analysis.
school_wave <- bcs |>
  build_bq_flags() |>
  school_building_rows(links, use_campus = USE_CAMPUS_LINKS) |>
  collapse_to_school(FLAG_VARS, size = TRUE) |>
  fill_from_other_wave(VARS)

# How many school-waves were observed, filled, or are still missing
fill_summary <- map(VARS, \(v) {
  school_wave |>
    summarise(
      var = v, n_school_waves = n(),
      observed = sum(.data[[paste0(v, "_filled")]] %in% 0),
      filled = sum(.data[[paste0(v, "_filled")]] %in% 1),
      still_missing = sum(is.na(.data[[v]])),
      .by = year
    )
}) |>
  list_rbind() |>
  arrange(var, year)
print(fill_summary, n = Inf)

## School x school year ----
# Each school year takes the most recent survey wave at or before it
school_year <- tibble(
  sch_yr_end = SCH_YR_ENDS, wave = wave_for_school_year(SCH_YR_ENDS)
) |>
  inner_join(school_wave, by = c("wave" = "year"),
             relationship = "many-to-many") |>
  select(ncessch, sch_yr_end, wave, campus_link, all_of(VARS), ends_with("_filled"))

## ===============================================
#' Block group cells by method ----
## ===============================================

## Average over assigned schools ----
# One year of one crosswalk at a time keeps memory small. A and B average the
# flags over the assigned schools (weights rescaled over schools with a
# value); C and D take the one assigned school's value.
crosswalk_cols <- c("bg_id", "grade", "age", "sch_yr_end", "ncessch", "weight")

coverage <- map(METHODS, \(m) {
  cat("Method", m, "...\n")
  crosswalk <- open_dataset(here("data", "crosswalks", m))

  map(SCH_YR_ENDS, \(y) {
    crosswalk_year <- crosswalk |>
      filter(sch_yr_end == y) |>
      select(all_of(crosswalk_cols[-4])) |>
      collect() |>
      mutate(sch_yr_end = y)

    # A school year without crosswalk rows is skipped
    if (nrow(crosswalk_year) == 0) {
      message("  school year ", y, ": no crosswalk rows, skipped")
      return(NULL)
    }

    cells <- link_cells(
      crosswalk_year, filter(school_year, sch_yr_end == y), VARS,
      any_vars = FLAG_VARS
    )

    # One row per block group x grade, as in the crosswalk
    stopifnot(nrow(cells) == nrow(distinct(crosswalk_year, bg_id, grade)))

    write_dataset(
      mutate(cells, method = m), here("data", "analytic_vars", m),
      partitioning = "sch_yr_end", format = "parquet",
      existing_data_behavior = "overwrite"
    )

    # Share of cells with a value, mean share of weight observed, and mean
    # share filled, per variable
    map(VARS, \(v) {
      tibble(
        method = m, sch_yr_end = y, var = v, n_cells = nrow(cells),
        pct_cells_with_value = 100 * mean(!is.na(cells[[v]])),
        mean_campus_link_share = mean(cells$campus_link_share, na.rm = TRUE),
        mean_share_observed = mean(cells[[paste0(v, "_obs")]]),
        pct_filled = 100 * mean(cells[[paste0(v, "_filled")]] > 0, na.rm = TRUE)
      )
    }) |>
      list_rbind()
  }) |>
    list_rbind()
}) |>
  list_rbind()

## ===============================================
#' Checks ----
## ===============================================

# Cells with no value at all for a variable, by method (after the fill)
coverage |>
  summarise(pct_cells_missing = round(100 - mean(pct_cells_with_value), 2),
            .by = c(method, var)) |>
  tidyr::pivot_wider(names_from = method, values_from = pct_cells_missing) |>
  print(n = Inf)

## ===============================================
#' Exports ----
## ===============================================

saveRDS(school_year, file.path(OUT_PATH, "school_year_values.rds"))
write_csv(fill_summary, file.path(RESULTS_PATH, "final_variable_fill_summary.csv"))
write_csv(coverage, file.path(RESULTS_PATH, "final_variable_coverage.csv"))
