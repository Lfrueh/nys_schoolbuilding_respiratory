#' Effect modification of the PM2.5 association by building conditions: the
#' primary analysis (school-year months, assignment method D, all respiratory
#' visits), for all visits and split by ED visits vs inpatient. Every building
#' condition is tested: the single binary conditions, the two combined flags (any
#' moisture-related, any ventilation-related condition), the ventilation defect
#' flag, two ordinal counts (0, 1, 2+) and year built (three eras); names and
#' order are in building_conditions.R. The model is the saved final specification (03_model_building.R), fit
#' with the shared helpers, so it is the same model as the main effects (04), the
#' stratified (06) and the sensitivity (07) analyses. Table 2 follows; forest
#' plots are made by 11_make_forest_plots.R.
#' Run after 01_build_analytic_dataset.R and 04_main_effects.R; needs the
#' encrypted drive mounted.
#' Output: results/analytic/effect_modification/ (CSVs and Table 2)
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
OUT_DIR <- here("results", "analytic", "effect_modification")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The model: the saved specification of 03_model_building.R (PM2.5 lags,
# exposure-response and lag-response shapes, temperature adjustment, county
# clustering, reference value and contrast). Effect modification adds the PM2.5
# cross-basis multiplied by the building condition. There is no main effect of
# the condition: it is constant within a matched set (same block group, age and
# school year), so the strata absorb it.
pm_spec <- load_model_spec("pm25")
print_model_spec(pm_spec, interaction = TRUE)

# Building conditions (non-HVAC), from building_conditions.R. Method D gives each
# cell one school, so flags are 0/1. moisture_poor is already the adjusted flag
# (Fair with 2+ other moisture signs is downgraded to Poor in nysed_bcs_extraction);
# there is no moisture_poor_adj column. ventilation_poor_adj is the same idea for
# ventilation. The combined flags and the defect flag are derived below.
METHOD <- "D"
EM_VARS <- BC_BINARY
COUNT_VARS <- BC_COUNTS
VAR_LABELS <- c(BC_LABELS, year_built_cat = "Year built")
VAR_LABELS_TABLE <- c(BC_LABELS_TABLE, year_built_cat = "Year built")

# Year built (era of construction), three groups. The school's year built is the
# gsf-weighted mean over its buildings (09_create_final_analytic_variables.R).
# Cut points follow building-material and code changes: asbestos spray insulation
# was restricted from 1973 and lead paint banned in 1978 (PCB caulk and ballasts
# ended in 1979), so "1950-1979" is the post-war era built with those materials,
# and "1980 or later" the era after; "before 1950" is pre-war construction.
# Reference = the newest group (as for the deficiency counts, where fewer problems
# is the reference), so ratios read as "older vs newest". Coded 0 = newest.
YEAR_BUILT_BREAKS <- c(1950, 1980)
YEAR_BUILT_LABELS <- c("1980 or later", "1950-1979", "Before 1950")

## ===============================================
#' Data ----
## ===============================================

# Cases and controls with exposures ----
# One row per case day or control day: matched set, case flag, date, county (for
# clustering), visit type (inpt: 1 inpatient stay, 0 ED visit) and the lags
temp_lag_cols <- unname(unlist(map(pm_spec$adjust, "lag_cols")))
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, inpt,
         all_of(pm_spec$lag_cols), all_of(temp_lag_cols)) |>
  collect() |>
  as_tibble()   # arrow can return a data.table

# Rows kept: PM2.5 present and September-June only (school is out in July and
# August; sensitivity analysis 07 keeps them)
expo <- expo |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

## Building conditions (method D) ----
# Joined on matched set and date: the building rows have the same case and
# control days as analytic_aim2. A condition is constant within a matched set.
# Columns are named <condition>__<method>, as the helpers expect.
# Year built groups are coded 0 = newest (reference), 1, 2 = oldest. Missing stays
# missing: a case whose school has no year built drops out of that model only (its
# N is reported in the results).
mods <- open_dataset(BCS_PATH) |>
  filter(bcs_method == METHOD) |>
  select(stratum_id, ccdate, all_of(BC_RAW), year_built) |>
  collect() |>
  as_tibble() |>
  mutate(year_built_cat = length(YEAR_BUILT_BREAKS) - findInterval(year_built, YEAR_BUILT_BREAKS),
         year_built = NULL) |>
  rename_with(\(x) paste0(x, "__", METHOD), -c(stratum_id, ccdate))

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))   # the join must not add or drop rows

## Binary conditions ----
# ~1% of cells have a school with several buildings (then a floor-area share):
# "poor" when at least BINARY_CUT of the school's area is poor. The ventilation
# defect flag and the two combined flags are derived here. Missing stays missing.
# The ordinal counts are cut to 0, 1, 2+ at the model step.
BINARY_CUT <- 0.5
dat <- add_condition_flags(dat, METHOD, BINARY_CUT)

## One sample for all conditions ----
# Matched sets whose school has no value for a building condition are dropped when
# the analytic data are built (01_build_analytic_dataset.R), so all models here and
# the main effects use the same cases.
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(dat[paste0(c(EM_VARS, COUNT_VARS), "__", METHOD)]))

## ===============================================
#' Fit ----
## ===============================================

# One model per visit type x condition (3 x 11), each refit with the temperature
# adjustment on millions of rows, so this takes a while. For each: the PM2.5 x
# condition interaction columns, conditional logistic regression, the rate ratio
# per pm_spec$per at every level, the ratio of rate ratios of each level vs the
# reference, and the Wald tests (see effect_modification.R).
fits <- run_em_grid(dat, pm_spec, EM_VARS, METHOD, count_vars = COUNT_VARS,
                    cat_vars = list(year_built_cat = YEAR_BUILT_LABELS))

# run_em_grid() reports a failed model and carries on; a missing model would leave
# a hole in Table 2 and in the multiplicity adjustment, so stop (listing which)
stop_if_failures()

## Reshape to one table of rate ratios and one of ratios of rate ratios ----
# Reference level of each condition (the term suffix after " vs ")
ref_term <- c(set_names(rep("0", length(EM_VARS)), EM_VARS),
              set_names(rep("0", length(COUNT_VARS)), COUNT_VARS),
              year_built_cat = YEAR_BUILT_LABELS[1])
level_labels <- c(
  map(set_names(EM_VARS), \(v) c("Absent", "Present")),
  map(set_names(COUNT_VARS), \(v) c("0", "1", "2+")),
  list(year_built_cat = YEAR_BUILT_LABELS)
)

# Rate ratio at each level ("RR at modifier = 1" for a binary condition, "RR at
# 2+" for a count, "RR at <era>" for year built)
em_rr <- fits |>
  filter(str_starts(term, "RR at")) |>
  mutate(level = if_else(variable %in% EM_VARS,
                         if_else(str_ends(term, "= 1"), "Present", "Absent"),
                         str_remove(term, "^RR at "))) |>
  select(visit, variable, level, n_cases, estimate, lo, hi, n_clusters)

# Ratio of rate ratios of each non-reference level vs the reference level
em_ratio <- fits |>
  filter(str_starts(term, "Ratio of RRs, ")) |>
  mutate(suffix = paste0(" vs ", unname(ref_term[variable]))) |>
  filter(endsWith(term, suffix)) |>
  mutate(level = substr(str_remove(term, "^Ratio of RRs, "), 1,
                        nchar(str_remove(term, "^Ratio of RRs, ")) - nchar(suffix)),
         level = if_else(variable %in% EM_VARS, "Present", level)) |>
  select(visit, variable, level, n_cases, estimate, lo, hi,
         p_interaction, p_joint, n_clusters)

# Every level of every condition must be there (a renamed term would drop rows)
stopifnot(
  nrow(em_rr) == length(VISIT_TYPES) * sum(lengths(level_labels)),
  nrow(em_ratio) == length(VISIT_TYPES) * sum(lengths(level_labels) - 1L)
)

## ===============================================
#' Tables ----
## ===============================================

write_csv(em_rr, file.path(OUT_DIR, "pm25_em_rate_ratios.csv"))
write_csv(em_ratio, file.path(OUT_DIR, "pm25_em_ratio_of_rrs.csv"))
print(em_ratio, n = Inf)

## Table 2 ----
# One row per building condition and visit type: PM2.5 RR at each level, the
# ratio of RRs vs the reference level and the joint interaction p. The main
# effect from 04_main_effects.R is the first row of each visit type. The age-band
# and diagnosis main effects are in 04's pm25_main_effects.csv.
fmt <- \(est, lo, hi) sprintf("%.2f (%.2f, %.2f)", est, lo, hi)

main_effects <- read_csv(here("results", "analytic", "main_effects",
                              "pm25_main_effects.csv"), show_col_types = FALSE)
# 04 now also writes age-band and diagnosis strata; Table 2 needs only the
# overall (all ages, all respiratory) model per visit type
table2_main <- main_effects |>
  filter(age_band == "All ages", dx_group == "All respiratory") |>
  transmute(visit, condition = "Main effect (all schools)", level = "", rr = rr_ci,
            ratio = "", p = "", p_fdr = "", p_joint = "")

# p is the test of the cumulative ratio of rate ratios (1 df per indicator, so
# its p agrees with the ratio's interval); p_joint is the secondary joint test of
# all interaction coefficients, which also picks up lag-shape differences.
# FDR-adjusted interaction p-values (Benjamini-Hochberg): the family is the
# building conditions (binary, combined and count) within one visit type, the same method
# as the stratified analyses (06). The raw p is kept in the table next to it.
fmt_p_tab <- \(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
fdr <- em_ratio |>
  distinct(visit, variable, p_interaction) |>
  group_by(visit) |>
  mutate(p_fdr = p.adjust(p_interaction, method = "BH")) |>
  ungroup() |>
  select(visit, variable, p_fdr)

table2_em <- em_rr |>
  group_by(visit, variable) |>
  summarize(rr = paste(fmt(estimate, lo, hi), collapse = " / "), .groups = "drop") |>
  left_join(
    em_ratio |>
      group_by(visit, variable) |>
      summarize(level = paste(level, collapse = " / "),
                ratio = paste(fmt(estimate, lo, hi), collapse = " / "),
                p = fmt_p_tab(first(p_interaction)),
                p_joint = fmt_p_tab(first(p_joint)),
                .groups = "drop"),
    by = c("visit", "variable")
  ) |>
  left_join(fdr, by = c("visit", "variable")) |>
  transmute(visit, condition = VAR_LABELS_TABLE[variable], level, rr, ratio, p,
            p_fdr = fmt_p_tab(p_fdr), p_joint)

table2 <- bind_rows(table2_main, table2_em) |>
  mutate(visit = factor(visit, levels = names(VISIT_TYPES))) |>
  arrange(visit, factor(condition, levels = c("Main effect (all schools)",
                               unname(VAR_LABELS_TABLE[c(BC_ORDER, "year_built_cat")]))))
print(table2, n = Inf)
write_csv(table2, file.path(OUT_DIR, "table2_main_and_em.csv"))


