#' Stratified analyses: PM2.5 main effect and effect modification by building
#' conditions within strata of (1) diagnosis group, (2) age / school level,
#' (3) the assigned school's locale and its district's child poverty rate (SAIPE;
#' stand-ins for district sociodemographics). Method D,
#' school-year months, temperature-adjusted; every stratum is fitted for all
#' visits, ED visits and inpatient.
#' Run after 04_main_effects.R; needs the encrypted drive mounted.
#' Output: results/analytic/stratified/ (CSVs; forest plots are made by 11_make_forest_plots.R)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dlnm)
library(tidyverse)
library(here)
library(survival)
library(arrow)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "model_building.R"))
source(here("R", "00_helper_functions", "effect_modification.R"))
source(here("R", "00_helper_functions", "analysis_run.R"))
source(here("R", "00_helper_functions", "building_conditions.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
SPEC_DIR <- here("results", "analytic", "model_building")
OUT_DIR <- here("results", "analytic", "stratified")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pm_spec <- load_model_spec("pm25", SPEC_DIR)   # temperature-adjusted
print_model_spec(pm_spec, interaction = TRUE)   # prints the model this script runs

# Strata test only the two combined binary flags (any moisture-related condition
# vs none, any ventilation-related condition vs none; building_conditions.R). The
# single conditions, counts and year built are left to the primary analysis (05):
# fewer tests per stratum, and the combined flags have more cases with the condition.
EM_VARS <- BC_STRATA
VAR_LABELS <- BC_LABELS
METHOD <- "D"

# Diagnosis groups: clinically distinct mechanisms. Influenza is its own group
# (epidemic, seasonal); URI is kept apart from lower respiratory infection
# (more than half of cases). Respiratory failure is not an outcome in this study.
# Same grouping as the exploratory report.
DX_GROUPS <- list(
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Respiratory symptoms"        = "resp_symptoms"
)

# Age bands (AGE_BANDS) come from analysis_run.R: school level, grade = age - 5

## ===============================================
#' Data ----
## ===============================================

# Cases and controls with exposures ----
# One row per case day or control day: matched set, case flag, date, county
# (for clustering), diagnosis group, visit type (inpt: 1 inpatient stay, 0 ED
# visit), the PM2.5 lags and the temperature lags used for adjustment
temp_lag_cols <- unname(unlist(map(pm_spec$adjust, "lag_cols")))
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, resp_group, inpt,
         bg_id, age,
         all_of(pm_spec$lag_cols), all_of(temp_lag_cols)) |>
  collect() |>
  as_tibble() |>   # arrow can return a data.table
  # age is stored as text in the analytic data; the crosswalk joins on integer age
  mutate(age = as.integer(age))

## Rows kept ----
# Rows without PM2.5 are dropped (they cannot enter the model). July and August
# are dropped because school is out, so a child's school is not the exposure
# setting (sensitivity analysis 07 keeps them).
expo <- expo |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

# Building conditions (method D) ----
# Joined on matched set and date: the building rows have the same case and
# control days as analytic_aim2. The condition is constant within a matched
# set (same block group, age and school year).
mods <- open_dataset(BCS_PATH) |>
  filter(bcs_method == METHOD) |>
  select(stratum_id, ccdate, all_of(BC_RAW)) |>
  collect() |>
  as_tibble() |>
  rename_with(\(x) paste0(x, "__", METHOD), -c(stratum_id, ccdate))

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))   # the join must not add or drop rows

## Binary conditions ----
# Method D gives each cell one school, so its flags are 0/1, except for the ~1%
# of cells whose school has several buildings (then a floor-area share): those
# are "poor" when at least BINARY_CUT of the school's area is poor. The combined
# flags are derived from the single conditions. Missing stays missing.
BINARY_CUT <- 0.5
dat <- add_condition_flags(dat, METHOD, BINARY_CUT)

## One sample for all conditions ----
# Matched sets whose school has no value for a building condition are dropped when
# the analytic data are built (01_build_analytic_dataset.R), as in 05.
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(dat[paste0(c(EM_VARS, BC_RAW), "__", METHOD)]))

## School crosswalk: school traits ----
# Visits belong to the school year that ends the following June from September
# on (capped at 2020, the last crosswalk year, as in 01_build_analytic_dataset.R).
# With block group and age, that keys the method D crosswalk: one assigned school
# per block group x age x school year.
dat <- dat |>
  mutate(sch_yr_end = pmin(lubridate::year(ccdate) +
                             as.integer(lubridate::month(ccdate) >= 9), 2020L))

cells <- open_dataset(here("data", "crosswalks", METHOD)) |>
  select(bg_id, age, sch_yr_end, leaid, ncessch, overlap_flag, district_fallback) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end)) |>
  # locale and district child poverty (SAIPE) of the assigned school (stand-ins for
  # district sociodemographics)
  left_join(select(readRDS(here("data", "ccd", "ccd_school_covariates.rds")),
                   ncessch, sch_yr_end, locale_group, district_child_poverty),
            by = c("ncessch", "sch_yr_end")) |>
  select(-leaid, -ncessch)

n_before <- nrow(dat)
dat <- left_join(dat, cells, by = c("bg_id", "age", "sch_yr_end"))
stopifnot(nrow(dat) == n_before)   # one crosswalk row per cell

# District child poverty (SAIPE) in thirds of the cases' schools (cut points from
# the case rows, so each third holds about the same number of cases)
pov_cuts <- quantile(dat$district_child_poverty[dat$case == 1], c(1 / 3, 2 / 3), na.rm = TRUE)
dat <- dat |>
  mutate(pov_third = cut(district_child_poverty, c(-Inf, pov_cuts, Inf),
                         labels = c("Low poverty", "Middle poverty", "High poverty")))
print(pov_cuts)

## ===============================================
#' Strata ----
## ===============================================

# One list entry per stratum: family, level and the function that makes its rows
make_strata <- function(family, levels, keep_fn) {
  imap(levels, \(x, nm) list(family = family, level = nm,
                             keep = \(d) keep_fn(d, x)))
}

strata <- c(
  make_strata("Diagnosis", DX_GROUPS, \(d, x) filter(d, resp_group %in% x)),
  make_strata("Age / school level", AGE_BANDS, \(d, x) filter(d, age %in% x)),
  make_strata("Locale", set_names(c("city", "suburb", "town", "rural")) |> as.list(),
              \(d, x) filter(d, locale_group == x)),
  make_strata("District child poverty", set_names(levels(dat$pov_third)) |> as.list(),
              \(d, x) filter(d, pov_third == x))
)
# District open enrollment is not a stratifier here: it is a sensitivity analysis
# (07_sensitivity.R), so it is not part of the multiple-comparison family below.

## ===============================================
#' Fit ----
## ===============================================

# Each fit refits the temperature adjustment, so this takes a long while:
# strata x visit types x building conditions.
fits <- run_em_strata(dat, pm_spec, strata, EM_VARS, METHOD)

## ===============================================
#' Exports ----
## ===============================================

# Tables ----
write_csv(fits$main, file.path(OUT_DIR, "stratified_main_effects.csv"))
write_csv(fits$em, file.path(OUT_DIR, "stratified_em_all_terms.csv"))
# A failed model is left out of the CSVs above (and of the multiplicity adjustment
# below), so stop and name it rather than carry on with fewer tests
stop_if_failures()

ratio_tab <- fits$em |>
  tidy_ratio(VAR_LABELS, group_cols = c("family", "level", "visit")) |>
  # p is the test of the cumulative ratio of rate ratios (1 df per indicator, so
  # it agrees with the ratio's interval); p_joint is the secondary joint test of
  # all interaction coefficients, which also reacts to lag-shape differences.
  # False discovery rate (Benjamini-Hochberg), separately within each stratifying
  # variable (family) and visit type: each family asks one question (does effect
  # modification differ by diagnosis / age / locale / poverty?), so a family is 2 flags
  # x its strata (6 to 10 tests). These are exploratory, so the aim is to limit the
  # share of false leads among the flagged results, not to prove any one. The raw p
  # stays alongside.
  left_join(
    fits$em |>
      tidy_ratio(VAR_LABELS, group_cols = c("family", "level", "visit")) |>
      distinct(family, level, visit, variable, p_interaction) |>
      group_by(visit, family) |>
      mutate(p_fdr_value = p.adjust(p_interaction, method = "BH")) |>
      ungroup() |>
      select(-p_interaction),
    by = c("family", "level", "visit", "variable")
  ) |>
  mutate(ratio_ci = fmt_rr(estimate, lo, hi), p = fmt_p(p_interaction),
         p_fdr = fmt_p(p_fdr_value)) |>
  select(-p_fdr_value)
write_csv(ratio_tab, file.path(OUT_DIR, "stratified_ratio_of_rrs.csv"))
print(ratio_tab |> select(family, level, visit, label, ratio_ci, p, p_fdr, p_joint), n = 60)

# Forest plots ----
# Made from the CSVs above by 11_make_forest_plots.R, so they can be redrawn
# without refitting the models.
