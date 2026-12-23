#' Descriptive statistics for the analytic sample (the cases the models use:
#' non-NYC, school-year months, building condition and exposure present):
#' Table 1 (cases by diagnosis group, age and period, with PM2.5), prevalence of
#' the seven building conditions (method D) at the case and school level, how the
#' conditions relate to each other, exposure distributions, maps of the
#' conditions, and supplemental figures (diagnosis by age and over time, inpatient
#' stays admitted through the ED, PM2.5 at
#' the school vs at home), and the public school share of children from the ACS.
#' Run after 01_build_analytic_dataset.R; needs the encrypted drive mounted. The ACS section
#' needs a Census API key and internet only the first time (see its section).
#' Output: results/analytic/descriptives/ (CSVs and figures, counts and summaries only)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(arrow)
library(sf)
library(here)
library(ggtext)   # bold group headings in the Table 2 heatmap's row labels
library(tidycensus)   # public school share section (needs a Census API key)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "bq_link.R"))   # school_year_building_age()
source(here("R", "00_helper_functions", "analysis_run.R"))   # AGE_BANDS
source(here("R", "00_helper_functions", "building_conditions.R"))
source(here("R", "00_helper_functions", "number_format.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
EXPOSURE_PATH <- file.path(LF_PATH, "env-exposures", "maxlag_14")
OUT_DIR <- here("results", "analytic", "descriptives")
# Building age is made here from the BCS building table (it is not in the
# analytic variables): same inputs as 09_create_final_analytic_variables.R
BCS_PATH <- here("data", "bcs", "bcs_building_year.rds")
LINKS_PATH <- here("data", "bcs", "building_school_links.rds")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Same definitions as 05_effect_modification.R: method D gives each cell one
# school; binary flags are "present" at >= BINARY_CUT of the school's floor area,
# counts are rounded and cut to 0, 1, 2+
METHOD <- "D"
BINARY_CUT <- 0.5
# Names, labels and order of the conditions: building_conditions.R. RAW_VARS are
# the columns in the data; the defect flag and the combined flags are derived in
# code_conditions().
EM_VARS <- BC_BINARY
COUNT_VARS <- BC_COUNTS
RAW_VARS <- BC_RAW
ALL_VARS <- BC_ORDER
VAR_LABELS <- BC_LABELS
# Year built groups (as in 05_effect_modification.R, here oldest first for reading)
YEAR_BUILT_BREAKS <- c(1950, 1980)
YEAR_BUILT_LABELS <- c("Before 1950", "1950-1979", "1980 or later")
VAR_LABELS <- c(VAR_LABELS, year_built_grp = "Year built")

# Diagnosis groups, age bands and visit types as in 06_stratified.R (diagnosis and
# age are constant within a matched set)
DX_GROUPS <- list(
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Respiratory symptoms"        = "resp_symptoms"
)
# Age bands (AGE_BANDS) come from analysis_run.R, as in 04 and 06 (also used in
# Table 1 and the PM2.5 comparison)
PERIODS <- list("2005-2009" = 2005:2009, "2010-2014" = 2010:2014,
                "2015-2019" = 2015:2019)
VISITS <- c("All visits", "ED visits", "Inpatient")
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)

fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE, trim = TRUE)
fmt_pct <- \(x) sprintf("%.1f", x)

## ===============================================
#' Data ----
## ===============================================

# Cases ----
# One row per case (the control days are only needed for the exposure summary).
# Same rows as the models: PM2.5 present, September-June only. A visit belongs to
# the school year that ends the following June from September on (capped at 2020,
# the last crosswalk year, as in 01_build_analytic_dataset.R).
cases <- open_dataset(AIM2_PATH) |>
  filter(case == 1) |>
  select(stratum_id, ccdate, county_fips, bg_id, inpt, age, resp_group,
         asthma_exacerbation, dx_cd, pm25_lag0, temp_mean_lag0,
         emerg_admit_ind) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age),   # stored as text
         year = lubridate::year(ccdate),
         sch_yr_end = pmin(year + as.integer(lubridate::month(ccdate) >= 9), 2020L),
         visit = if_else(inpt == 1, "Inpatient", "ED visits"),
         # code without the decimal point, upper case (as in resp_icd.R)
         dx_code = toupper(gsub("[^A-Za-z0-9]", "", dx_cd))) |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

dx_lookup <- imap(DX_GROUPS, \(x, nm) tibble(resp_group = x, dx_group = nm)) |>
  list_rbind()
cases <- left_join(cases, dx_lookup, by = "resp_group")
if (anyNA(cases$dx_group)) {
  warning(sum(is.na(cases$dx_group)), " cases have a diagnosis group outside DX_GROUPS")
}
message("Analytic cases: ", fmt_n(nrow(cases)), " (the main effects' N for all visits)")

# Building conditions of each case's cell (method D) ----
# Block group x age x school year cell values, joined on the case's own cell, so
# no individual data are needed from the (much larger) analytic_bcs dataset.
cell_cols <- c(RAW_VARS, paste0(RAW_VARS, "_filled"), "year_built", "year_built_filled",
               "campus_link_share")
cells <- open_dataset(here("data", "analytic_vars", METHOD)) |>
  select(bg_id, age, sch_yr_end, all_of(cell_cols)) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end))

n_before <- nrow(cases)
cases <- left_join(cases, cells, by = c("bg_id", "age", "sch_yr_end"))
stopifnot(nrow(cases) == n_before)   # one cell per block group x age x school year
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(cases[RAW_VARS]))

# Binary flags to 0/1 (plus the defect flag and the combined flags, derived from
# the single conditions) and counts to 0, 1, 2+ (as in the models). The derived
# flags come first, from the counts before they are rounded.
code_conditions <- \(d) add_condition_flags(d, NULL, BINARY_CUT, filled = TRUE) |>
  mutate(across(all_of(COUNT_VARS), \(x) pmin(as.integer(round(x)), 2L)),
         year_built_grp = cut(year_built, c(-Inf, YEAR_BUILT_BREAKS, Inf),
                              labels = YEAR_BUILT_LABELS, right = FALSE))
cases_c <- code_conditions(cases)

# Visit-type subsets: All visits is every case
# (`visit` is then the group: "All visits" plus each visit type)
by_visit <- \(d) bind_rows(mutate(d, visit = "All visits"), d)

## ===============================================
#' Table 1: cases by diagnosis group, age and period ----
## ===============================================

# N and PM2.5 ----
# PM2.5 on the day of the visit (lag 0). Two summaries: over cases, and over block
# groups (each block group's mean first, so a block group with many cases does
# not dominate: "mean PM2.5 at the block group level").
summarise_cases <- \(d) {
  bg <- summarise(d, bg_pm = mean(pm25_lag0), .by = bg_id)
  tibble(n = nrow(d), pm_mean = mean(d$pm25_lag0), pm_sd = sd(d$pm25_lag0),
         n_bgs = nrow(bg), bg_pm_mean = mean(bg$bg_pm), bg_pm_sd = sd(bg$bg_pm))
}

# Diagnosis subgroups ----
# Shown indented under their group in Table 1. They are defined on the ICD code
# (ICD-9 and ICD-10 prefixes, matched as in resp_icd.R) or on resp_group, and
# subgroups of a group can overlap or be a subset ("of which"), so they are not
# meant to sum to the group. Upper respiratory infection is split by the
# specific diagnosis (pharyngitis, tonsillitis and unspecified URI named; the
# smaller ones pooled in "Other URI"); lower
# respiratory infection by pneumonia vs bronchitis / bronchiolitis.
has_prefix <- \(d, prefixes) Reduce(`|`, map(prefixes, \(p) startsWith(d$dx_code, p)))
SUB <- "   - "   # indent in the table
DX_SUBGROUPS <- list(
  "Asthma & rhinitis" = list(
    "Asthma"                        = \(d) d$resp_group == "asthma",
    "of which exacerbation"         = \(d) d$resp_group == "asthma" & d$asthma_exacerbation %in% TRUE,
    "Rhinitis"                      = \(d) d$resp_group == "rhinitis"),
  "Upper respiratory infection" = list(
    "Pharyngitis"                   = \(d) has_prefix(d, c("462", "J02")),
    "Tonsillitis"                   = \(d) has_prefix(d, c("463", "J03")),
    "Acute URI, unspecified"        = \(d) has_prefix(d, c("465", "J06")),
    # the small ones (common cold, sinusitis, laryngitis / croup) are pooled
    "Other URI (cold, sinusitis, laryngitis, croup)" =
      \(d) d$resp_group == "acute_uri" & !has_prefix(d, c("462", "J02", "463", "J03", "465", "J06"))),
  "Lower respiratory infection" = list(
    "Pneumonia"                     = \(d) d$resp_group == "pneumonia",
    "Acute bronchitis / bronchiolitis" = \(d) d$resp_group == "acute_lri",
    "Bronchitis, not specified"     = \(d) d$resp_group == "bronchitis_nos")
)   # influenza and respiratory symptoms stay one group each

dx_panels <- imap(DX_GROUPS, \(x, nm) {
  group_row <- list(list(panel = "Diagnosis group", level = nm, row_type = "group", depth = 0L,
                         rows = \(d) filter(d, dx_group == nm)))
  subs <- imap(DX_SUBGROUPS[[nm]], \(test, sub_nm) {
    list(panel = "Diagnosis group", level = paste0(SUB, sub_nm), row_type = "subgroup",
         depth = if (startsWith(sub_nm, "of which")) 2L else 1L,
         rows = \(d) filter(d, dx_group == nm, test(d)))
  })
  c(group_row, unname(subs))
}) |> unlist(recursive = FALSE) |> unname()

panels <- c(
  list(list(panel = "Diagnosis group", level = "All respiratory", row_type = "group",
            depth = 0L, rows = \(d) d)),
  dx_panels,
  imap(AGE_BANDS, \(x, nm) list(panel = "Age group", level = nm, row_type = "group",
                                depth = 1L, rows = \(d) filter(d, age %in% x))),
  imap(PERIODS, \(x, nm) list(panel = "Period", level = nm, row_type = "group",
                              depth = 1L, rows = \(d) filter(d, year %in% x)))
) |> unname()

table1 <- map(VISITS, \(v) {
  dv <- if (v == "All visits") cases else filter(cases, visit == v)
  map(panels, \(p) bind_cols(tibble(visit = v, panel = p$panel, level = p$level,
                                     row_type = p$row_type, depth = p$depth),
                             summarise_cases(p$rows(dv)))) |>
    list_rbind()
}) |>
  list_rbind() |>
  # share of that visit type's cases
  mutate(pct = 100 * n / n[level == "All respiratory"], .by = visit)
write_csv(table1, file.path(OUT_DIR, "table1_cases_long.csv"))

# Formatted: one row per level, three columns per visit type ----
table1_fmt <- table1 |>
  transmute(
    panel, level, row_type, depth, visit,
    `N (%)` = paste0(fmt_n(n), " (", fmt_pct(pct), ")"),
    `PM2.5, cases: mean (SD)` = sprintf("%.1f (%.1f)", pm_mean, pm_sd),
    `PM2.5, block groups: mean (SD)` = sprintf("%.1f (%.1f)", bg_pm_mean, bg_pm_sd),
    `Block groups` = fmt_n(n_bgs)
  ) |>
  pivot_longer(-c(panel, level, row_type, depth, visit), names_to = "stat", values_to = "value") |>
  pivot_wider(names_from = c(visit, stat), values_from = value, names_sep = " | ")
write_csv(table1_fmt, file.path(OUT_DIR, "table1_cases.csv"))

print(table1_fmt, width = Inf)

## ===============================================
#' Building conditions: prevalence ----
## ===============================================

# Case level ----
# Share of cases whose school has each condition (binary), and the 0 / 1 / 2+
# split of the counts, by visit type; plus the share of cases whose value was
# filled from another survey wave.
prev_case <- by_visit(cases_c) |>
  nest(.by = visit) |>
  mutate(res = map(data, \(d) {
    n_all <- nrow(d)
    d |>
      pivot_longer(all_of(ALL_VARS), names_to = "variable", values_to = "x") |>
      mutate(level = if_else(variable %in% EM_VARS,
                             if_else(x == 1, "Present", "Absent"),
                             c("0", "1", "2+")[x + 1L])) |>
      filter(variable %in% COUNT_VARS | level == "Present") |>
      count(variable, level, name = "n") |>
      mutate(pct = 100 * n / n_all, n_cases = n_all)
  })) |>
  select(-data) |>
  unnest(res)

# Year built: share of cases in each group (of the cases whose school has a year built)
prev_case <- by_visit(cases_c) |>
  filter(!is.na(year_built_grp)) |>
  count(visit, variable = "year_built_grp", level = as.character(year_built_grp),
        name = "n") |>
  mutate(n_cases = sum(n), pct = 100 * n / n_cases, .by = visit) |>
  bind_rows(prev_case, y = _)

# Share of case values filled from another wave ----
filled <- by_visit(cases_c) |>
  summarise(across(all_of(paste0(c(ALL_VARS, "year_built"), "_filled")),
                   \(x) 100 * mean(x > 0, na.rm = TRUE)),
            .by = visit) |>
  pivot_longer(-visit, names_to = "variable", values_to = "pct_filled") |>
  mutate(variable = str_remove(variable, "_filled$"),
         variable = if_else(variable == "year_built", "year_built_grp", variable))

# School level ----
# Each distinct school x school year that is assigned to a case's cell, with its own
# values (not weighted by the number of cases)
crosswalk <- open_dataset(here("data", "crosswalks", METHOD)) |>
  select(bg_id, age, sch_yr_end, ncessch, dist_m, overlap_flag, district_fallback,
         defacto) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end))

case_cells <- distinct(cases, bg_id, age, sch_yr_end)
case_schools <- case_cells |>
  inner_join(crosswalk, by = c("bg_id", "age", "sch_yr_end")) |>
  distinct(ncessch, sch_yr_end)

school_vals <- readRDS(here("data", "analytic_vars", "school_year_values.rds")) |>
  semi_join(case_schools, by = c("ncessch", "sch_yr_end")) |>
  select(ncessch, sch_yr_end, all_of(RAW_VARS), all_of(paste0(RAW_VARS, "_filled")),
         year_built, year_built_filled) |>
  code_conditions()

prev_school <- school_vals |>
  pivot_longer(all_of(ALL_VARS), names_to = "variable", values_to = "x") |>
  filter(!is.na(x)) |>
  mutate(level = if_else(variable %in% EM_VARS,
                         if_else(x == 1, "Present", "Absent"),
                         c("0", "1", "2+")[x + 1L])) |>
  filter(variable %in% COUNT_VARS | level == "Present") |>
  count(variable, level, name = "n") |>
  mutate(pct = 100 * n / nrow(school_vals), n_school_years = nrow(school_vals))

# Year built: share of school-years in each group (of those with a year built)
prev_school <- school_vals |>
  filter(!is.na(year_built_grp)) |>
  count(variable = "year_built_grp", level = as.character(year_built_grp), name = "n") |>
  mutate(n_school_years = sum(n), pct = 100 * n / n_school_years) |>
  bind_rows(prev_school, y = _)
message("Schools assigned to cases: ", n_distinct(case_schools$ncessch),
        " (", nrow(case_schools), " school-years)")

# Combined table: rows = condition and level, columns = case level by visit
# type, then school level
tab_prev <- prev_case |>
  transmute(variable, level, col = paste0("Cases, ", visit),
            value = paste0(fmt_n(n), " (", fmt_pct(pct), ")")) |>
  bind_rows(prev_school |>
              transmute(variable, level, col = "School-years",
                        value = paste0(fmt_n(n), " (", fmt_pct(pct), ")"))) |>
  pivot_wider(names_from = col, values_from = value) |>
  mutate(variable = factor(VAR_LABELS[variable], levels = unname(VAR_LABELS))) |>
  arrange(variable, factor(level, levels = c("Absent", "Present", "0", "1", "2+",
                                             YEAR_BUILT_LABELS)))
write_csv(prev_case, file.path(OUT_DIR, "conditions_prevalence_cases.csv"))
write_csv(prev_school, file.path(OUT_DIR, "conditions_prevalence_schools.csv"))
write_csv(filled, file.path(OUT_DIR, "conditions_pct_filled.csv"))
write_csv(tab_prev, file.path(OUT_DIR, "table_conditions.csv"))
print(tab_prev, width = Inf, n = Inf)

## ===============================================
#' Table 1: outcome, exposure and effect modifiers ----
## ===============================================

# One column per visit type. Sections: respiratory diagnoses (with subgroups),
# age group, time period, the exposure (PM2.5 on the day of the visit, median and
# interquartile range because it is right-skewed) and the effect modifiers (N and
# % of cases whose school has each building condition, from the case-level
# prevalence above). Saved as table1_overview.csv; 10_format_tables.R makes the
# Word table from it. The per-group PM2.5 values are in table1_cases.csv.
VISIT_COLS <- c("All visits" = "All visits", "ED visits" = "ED visits",
                "Inpatient" = "Hospitalizations")
# Percentages in the Word tables have 3 significant figures, not a fixed number of
# decimals
fmt_np <- \(n, pct) paste0(fmt_n(n), " (", fmt_sig(pct), ")")

# Outcome, age and period rows: N (%) of that visit type's cases
t1_counts <- table1 |>
  transmute(panel, depth, visit,
            label = level |> str_remove("^ +- ") |> str_remove("^Ages ") |>
              str_replace("-", "\u2013"),
            value = fmt_np(n, pct)) |>
  pivot_wider(names_from = visit, values_from = value)

# Exposure row: median (25th, 75th percentile) over cases
pm_row <- by_visit(cases) |>
  summarise(value = sprintf("%.1f (%.1f, %.1f)", median(pm25_lag0),
                            quantile(pm25_lag0, .25), quantile(pm25_lag0, .75)),
            .by = visit) |>
  pivot_wider(names_from = visit, values_from = value) |>
  mutate(label = "PM2.5 on the day of the visit, median (Q1, Q3)", depth = 0L)

# Effect modifier rows. Flags: one row ("present"). Counts and year built: a
# label row, then one indented row per level.
mod_value <- \(var, lev) prev_case |>
  filter(variable == var, level == lev) |>
  transmute(visit, value = fmt_np(n, pct)) |>
  pivot_wider(names_from = visit, values_from = value)
mod_rows <- c(
  # table order: moisture, then ventilation (building_conditions.R)
  map(ALL_VARS, \(v) {
    if (v %in% COUNT_VARS) {
      bind_rows(
        tibble(label = VAR_LABELS[[v]], depth = 0L),
        map(c("0", "1", "2+"), \(l) mutate(mod_value(v, l), label = l, depth = 1L)) |>
          list_rbind())
    } else {
      mutate(mod_value(v, "Present"), label = VAR_LABELS[[v]], depth = 0L)
    }
  }),
  list(bind_rows(
    tibble(label = "Year built", depth = 0L),
    map(YEAR_BUILT_LABELS, \(l) mutate(mod_value("year_built_grp", l),
                                       label = str_replace(l, "-", "\u2013"),
                                       depth = 1L)) |>
      list_rbind()))
) |>
  unname() |>
  list_rbind()

header_row <- \(title) tibble(label = title, depth = 0L, is_header = TRUE)
t1 <- bind_rows(
  filter(t1_counts, label == "All respiratory") |> mutate(label = "All cases"),
  header_row("Respiratory diagnoses"),
  filter(t1_counts, panel == "Diagnosis group", label != "All respiratory"),
  header_row("Age group"),
  filter(t1_counts, panel == "Age group"),
  header_row("Time period"),
  filter(t1_counts, panel == "Period"),
  header_row("Exposure"),
  pm_row,
  header_row("Effect modifiers: school building condition"),
  mod_rows
) |>
  mutate(is_header = coalesce(is_header, FALSE)) |>
  select(label, all_of(names(VISIT_COLS)), depth, is_header)
write_csv(t1, file.path(OUT_DIR, "table1_overview.csv"))


## ===============================================
#' Building age of each case's school ----
## ===============================================

# Used for the correlation of conditions with building age and PM2.5 (below, after
# the school-block-group PM2.5 is built) and for the table by school traits.

## Building age of each case's school ----
# Age in the school year of the visit, for the one school method D assigns to
# the case's cell (see school_year_building_age(): weighted mean year built,
# filled from other waves). Missing where the school has no year built.
school_age <- school_year_building_age(readRDS(BCS_PATH), readRDS(LINKS_PATH),
                                       2005:2020)
cases_age <- cases_c |>
  left_join(distinct(crosswalk, bg_id, age, sch_yr_end, ncessch),
            by = c("bg_id", "age", "sch_yr_end")) |>
  left_join(school_age, by = c("ncessch", "sch_yr_end"))
stopifnot(nrow(cases_age) == nrow(cases_c))   # one school per cell (method D)
message("Cases without a building age: ", fmt_pct(100 * mean(is.na(cases_age$building_age))), "%")

# The correlation matrix and plot (conditions, building age and PM2.5 at the school
# block group) are made below, after the school-block-group PM2.5 is built
# (section "Building conditions vs PM2.5 at the school").

## ===============================================
#' Building conditions by school characteristics ----
## ===============================================

# Do conditions differ by urbanicity or by the school's socioeconomic and racial
# makeup? Characteristics are the assigned school's, from the CCD (locale, share
# white) and its district's SAIPE child poverty rate (the same measure in every
# year, unlike lunch eligibility), joined on the school and school year. Shown for school-years (each school counted once per
# year, not weighted by cases) and for cases. English learner shares are not in
# the CCD school file we pulled (see 00_get_federal_school_data.R).
traits <- readRDS(here("data", "ccd", "ccd_school_covariates.rds")) |>
  select(ncessch, sch_yr_end, locale_group, district_child_poverty,
         pct_white, pct_black, pct_hispanic)

cases_t <- left_join(cases_age, traits, by = c("ncessch", "sch_yr_end"))
school_t <- left_join(school_vals, traits, by = c("ncessch", "sch_yr_end"))

# Thirds of the case rows (cut points from cases, applied to both levels so the
# groups mean the same thing); labels carry the cut points.
third_labels <- \(cuts, what) stringr::str_squish(c(
  sprintf("Low %s (<%.0f%%)", what, cuts[1]),
  sprintf("Middle %s (%.0f-%.0f%%)", what, cuts[1], cuts[2]),
  sprintf("High %s (>%.0f%%)", what, cuts[2])))
pov_cuts <- quantile(cases_t$district_child_poverty, c(1 / 3, 2 / 3), na.rm = TRUE, names = FALSE)
white_cuts <- quantile(cases_t$pct_white, c(1 / 3, 2 / 3), na.rm = TRUE, names = FALSE)
black_cuts <- quantile(cases_t$pct_black, c(1 / 3, 2 / 3), na.rm = TRUE, names = FALSE)
hisp_cuts <- quantile(cases_t$pct_hispanic, c(1 / 3, 2 / 3), na.rm = TRUE, names = FALSE)
# Column names of the characteristics shown in Table 2, in row order
TRAIT_NAMES <- c("Urbanicity", "District proportion students in poverty",
                 "School proportion non-Hispanic White", "School proportion Black",
                 "School proportion Hispanic")

# A missing characteristic is its own group ("Missing"), so each characteristic's
# groups add up to all rows
group_traits <- \(d) d |>
  mutate(
    Urbanicity = factor(str_to_sentence(locale_group),
                        levels = c("City", "Suburb", "Town", "Rural")),
    `District proportion students in poverty` = cut(district_child_poverty, c(-Inf, pov_cuts, Inf),
                                   right = FALSE, labels = third_labels(pov_cuts, "")),
    `School proportion non-Hispanic White` = cut(pct_white, c(-Inf, white_cuts, Inf), right = FALSE,
                                   labels = third_labels(white_cuts, "")),
    # Black and Hispanic shares are right-skewed (many schools near 0%), so the
    # lower cut points can be small; thirds of cases keep the groups the same size
    `School proportion Black` = cut(pct_black, c(-Inf, black_cuts, Inf), right = FALSE,
                                   labels = third_labels(black_cuts, "")),
    `School proportion Hispanic` = cut(pct_hispanic, c(-Inf, hisp_cuts, Inf), right = FALSE,
                                   labels = third_labels(hisp_cuts, "")),
    across(all_of(TRAIT_NAMES), \(x) fct_na_value_to_level(x, level = "Missing"))
  ) |>
  pivot_longer(all_of(TRAIT_NAMES),
               names_to = "characteristic", values_to = "group")

# One row per characteristic group: N, % with each flag, % with 2+ of each count,
# and the year built (share before 1950 and median)
summarise_conditions <- \(d, unit) d |>
  summarise(
    n = n(),
    across(all_of(EM_VARS), \(x) 100 * mean(x == 1, na.rm = TRUE)),
    across(all_of(COUNT_VARS), \(x) 100 * mean(x >= 2, na.rm = TRUE)),
    pct_built_before_1950 = 100 * mean(year_built < YEAR_BUILT_BREAKS[1], na.rm = TRUE),
    median_year_built = median(year_built, na.rm = TRUE),
    .by = c(characteristic, group)
  ) |>
  mutate(unit = unit, .before = 1)

# Group order: the factor levels of the groups (City, Suburb, ... / Low, Middle, High).
# Adding the all-cases row below makes `group` plain text, which would sort
# alphabetically (High, Low, Middle), so the order is kept explicitly.
g_all <- group_traits(cases_t)$group
group_order <- c("All cases", if (is.factor(g_all)) levels(g_all) else unique(g_all))

by_traits <- bind_rows(
  summarise_conditions(group_traits(school_t), "School-years"),
  # all cases (the overall row of Table 2 and its figure), first among the cases
  cases_t |> mutate(characteristic = "All", group = "All cases") |>
    summarise_conditions("Cases"),
  summarise_conditions(group_traits(cases_t), "Cases")
) |>
  # "Missing" last within its characteristic
  arrange(unit, factor(characteristic, levels = c("All", setdiff(unique(characteristic), "All"))),
          group == "Missing", factor(group, levels = unique(group_order)))
# Written unrounded: 10_format_tables.R rounds to 3 significant figures, which needs
# the second decimal for values under 10
write_csv(by_traits, file.path(OUT_DIR, "table_conditions_by_school_traits.csv"))
print(by_traits, width = Inf, n = Inf)

# Share of school-years in each "Missing" group
message("School-years without locale / district poverty / % white / % Black / % Hispanic: ",
        paste(sprintf("%.1f%%", 100 * c(mean(is.na(school_t$locale_group)),
                                         mean(is.na(school_t$district_child_poverty)),
                                         mean(is.na(school_t$pct_white)),
                                         mean(is.na(school_t$pct_black)),
                                         mean(is.na(school_t$pct_hispanic)))),
              collapse = " / "))

## Table 2: cases ----
# Rows: all cases, then each characteristic's groups (the same numbers as the
# heatmap below); columns: the conditions (% of cases
# whose school has the flag; for the counts, % with 2 or more) and year built.
# The numbers are in table_conditions_by_school_traits.csv (the "Cases" rows; 10_format_tables.R
# makes the Word table from them). No significance tests: descriptive table,
# differences are read from the percentages.
t2_cols <- c(ALL_VARS, "pct_built_before_1950", "median_year_built")


## Table 2 as a heatmap ----
# The same numbers as Table 2 (cases), one row per characteristic group, one column
# per condition. Cell text is the value; cell colour is the difference from all
# cases, so a row or column that stands out is easy to see even though the
# conditions differ a lot in how common they are. "Built before 1950 (%)" is
# coloured like the conditions; median year built is a different unit, so it is
# text on a plain tile. Saved to results/figures/.
hm_labels <- c(
  mold_water_damage = "Mold or\nwater\ndamage", moisture_poor = "Poor\nmoist.\nrating",
  water_intrusion_any = "Any\nwater\nintrusion", count_water_intrusion = "2+\nwater\nissues",
  moisture_any = "1+\nmoisture\nfaults", intake_hazard_any = "Air intake\nhazard",
  ventilation_poor_adj = "Poor\nvent.\nrating", vent_defect_any = "Any\nvent.\nissue",
  count_ventilation_faults = "2+\nvent.\nissues", ventilation_any = "1+\nvent.\nfaults",
  pct_built_before_1950 = "Built\nbefore\n1950 (%)", median_year_built = "Median\nyear\nbuilt"
)
stopifnot(setequal(names(hm_labels), t2_cols))   # same columns as Table 2
hm_cols <- names(hm_labels)
hm_domain <- c(rep("Moisture", 5), rep("Ventilation", 5), rep("Year built", 2))
HM_GAP_LIMIT <- 10   # percentage points; larger gaps are squished to the end colour

# "Missing" is its own group (last in its characteristic), a few dozen cases, so its
# percentages are noisy
hm_rows <- by_traits |>
  filter(unit == "Cases") |>
  mutate(characteristic = factor(characteristic, levels = c("All", setdiff(unique(characteristic), "All")))) |>
  arrange(characteristic)
hm_all <- filter(hm_rows, characteristic == "All")

# Row labels, top to bottom: all cases, then each characteristic as a bold heading
# with its groups indented under it (so the group names sit by their heading)
hm_lab <- \(group, n) paste0(group, " (N = ", scales::comma(n), ")")
hm_layout <- bind_rows(
  tibble(y = hm_lab(hm_all$group, hm_all$n), characteristic = "All", group = hm_all$group),
  map(setdiff(levels(hm_rows$characteristic), "All"), \(ch) {
    g <- filter(hm_rows, characteristic == ch)
    bind_rows(tibble(y = paste0("**", ch, "**"), characteristic = ch, group = NA_character_),
              tibble(y = paste0("\u00A0\u00A0\u00A0", hm_lab(g$group, g$n)),
                     characteristic = ch, group = g$group))
  }) |> list_rbind()
)

hm_long <- hm_rows |>
  pivot_longer(all_of(hm_cols), names_to = "condition", values_to = "pct") |>
  left_join(hm_all |> pivot_longer(all_of(hm_cols), names_to = "condition", values_to = "pct_all") |>
              select(condition, pct_all),
            by = "condition") |>
  left_join(select(hm_layout, y, characteristic, group), by = c("characteristic", "group")) |>
  mutate(gap = if_else(condition == "median_year_built", NA_real_, pct - pct_all),
         txt = if_else(condition == "median_year_built", sprintf("%.0f", pct), sprintf("%.1f", pct)),
         domain = factor(hm_domain[match(condition, hm_cols)],
                         levels = c("Moisture", "Ventilation", "Year built")),
         condition = factor(condition, levels = hm_cols, labels = hm_labels))

p_heat <- ggplot(hm_long, aes(condition, y)) +
  # median year built has no gap, so its tiles take the plain na.value fill
  geom_tile(aes(fill = gap), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = txt), size = 3) +
  facet_grid(. ~ domain, scales = "free_x", space = "free_x") +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0,
                       limits = c(-HM_GAP_LIMIT, HM_GAP_LIMIT), oob = scales::squish,
                       na.value = "grey94",
                       name = "Difference from\nall cases\n(percentage points)") +
  scale_x_discrete(position = "top") +
  # every row label in order, including the headings (they have no cells)
  scale_y_discrete(limits = rev(hm_layout$y)) +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(legend.position = "right", legend.title = element_text(size = 9),
        axis.line = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank(), panel.grid.major.y = element_blank(),
        panel.spacing = unit(0.25, "lines"),
        axis.text.y = ggtext::element_markdown(colour = "black", hjust = 0),
        axis.text.x.top = element_text(size = 7.5, lineheight = 0.9),
        strip.placement = "outside", strip.text.x = element_text(hjust = 0.5))
print(p_heat)
save_plot(p_heat, "figure_conditions_by_school_traits", here("results", "figures"),
          width = 10.5, height = 7, formats = c("png", "pdf"))

## ===============================================
#' Supplement: confidence of the school and district match ----
## ===============================================

# How sure is the link from each case's home block group to a school? Cases, in
# total and by the urbanicity (CCD locale) of the assigned school, with:
#  - district: block group almost entirely inside the serving district (overlap
#    > 95%) and no fallback to a second district ("high confidence");
#  - one school for the age: the serving district has a single school enrolling
#    that age that year, so no matching rule is needed (de facto assignment);
#  - building match: values come from matched buildings, not a campus-level link
#    (campus_link_share = 0; the building match score itself is not carried to
#    the analytic data);
#  - distance from the home block group to the assigned school (the crosswalk's
#    dist_m; see 03_build_candidates.R for how it is measured).
# Same definitions as 07_sensitivity.R and the school-vs-home PM2.5 supplement.
match_cases <- cases |>
  select(visit, bg_id, age, sch_yr_end, campus_link_share, resp_group, dx_group) |>
  left_join(distinct(crosswalk, bg_id, age, sch_yr_end, ncessch, dist_m, overlap_flag,
                     district_fallback, defacto),
            by = c("bg_id", "age", "sch_yr_end")) |>
  left_join(traits, by = c("ncessch", "sch_yr_end")) |>
  mutate(
    Urbanicity = factor(coalesce(str_to_sentence(locale_group), "Unknown"),
                        levels = c("City", "Suburb", "Town", "Rural", "Unknown")),
    district_high = overlap_flag %in% "Excellent" & !(district_fallback %in% TRUE),
    one_school = defacto %in% TRUE,
    building_matched = campus_link_share %in% 0
  )

summarise_match <- \(d, col) d |>
  summarise(
    n = n(),
    `High-confidence district assignment` = sum(district_high),
    `Only one school serving the age (no matching rule needed)` = sum(one_school),
    `Several candidate schools (matched by weighting)` = sum(!one_school),
    `Matched building (not a campus-level link)` = sum(building_matched),
    median_km = median(dist_m, na.rm = TRUE) / 1000,
    p90_km = quantile(dist_m, .9, na.rm = TRUE, names = FALSE) / 1000
  ) |>
  mutate(column = col)

match_tab <- bind_rows(
  summarise_match(match_cases, "All cases"),
  match_cases |> group_by(col = as.character(Urbanicity)) |>
    group_modify(\(d, k) summarise_match(d, k$col)) |> ungroup() |> select(-col)
)
write_csv(match_tab, file.path(OUT_DIR, "supp_match_confidence_long.csv"))

# Display version: N (%) per row, one column per group; distances as median (90th
# percentile) in km. Written as CSV for 10_format_tables.R.
count_rows <- match_tab |>
  pivot_longer(c(starts_with("High"), starts_with("Only"), starts_with("Several"),
                 starts_with("Matched")), names_to = "label", values_to = "k") |>
  mutate(value = paste0(fmt_n(k), " (", fmt_sig(100 * k / n), ")")) |>
  select(column, label, value)
dist_rows <- match_tab |>
  transmute(column, label = "Distance to assigned school, km: median (90th percentile)",
            value = sprintf("%.1f (%.1f)", median_km, p90_km))
n_rows <- match_tab |> transmute(column, label = "Cases", value = fmt_n(n))
match_out <- bind_rows(n_rows, count_rows, dist_rows) |>
  mutate(label = factor(label, levels = unique(label))) |>
  pivot_wider(names_from = column, values_from = value) |>
  arrange(label) |>
  mutate(label = as.character(label))
write_csv(match_out, file.path(OUT_DIR, "supp_match_confidence.csv"))
print(match_out, width = Inf)

## ===============================================
#' Supplement: diagnosis by urbanicity of the assigned school ----
## ===============================================

# Where each diagnosis's cases are assigned, by visit type: the share in city,
# suburban, town and rural schools. Used in the Results to say, for example, what
# share of pneumonia hospitalizations went to suburban schools (the stratified
# result for suburban schools may reflect that diagnosis). Pneumonia is shown on
# its own because it is part of the lower respiratory infection group.
dx_locale <- bind_rows(
  mutate(match_cases, diagnosis = "All respiratory"),
  filter(match_cases, !is.na(dx_group)) |> mutate(diagnosis = dx_group),
  filter(match_cases, resp_group == "pneumonia") |> mutate(diagnosis = "Pneumonia")
) |>
  count(visit, diagnosis, Urbanicity, name = "n") |>
  mutate(pct_of_diagnosis = round(100 * n / sum(n), 1), .by = c(visit, diagnosis)) |>
  arrange(visit, diagnosis, Urbanicity)
write_csv(dx_locale, file.path(OUT_DIR, "supp_dx_by_locale.csv"))
print(filter(dx_locale, diagnosis %in% c("All respiratory", "Pneumonia"), visit == "Inpatient"))

## ===============================================
#' Exposures: case days and control days ----
## ===============================================

# All rows (cases and their control days), school-year months. PM2.5 and mean
# temperature on the day (lag 0).
expo_all <- open_dataset(AIM2_PATH) |>
  select(case, ccdate, pm25_lag0, temp_mean_lag0) |>
  collect() |>
  as_tibble() |>
  filter(!lubridate::month(ccdate) %in% c(7, 8), !is.na(pm25_lag0)) |>
  mutate(day = if_else(case == 1, "Case days", "Control days"),
         year = lubridate::year(ccdate))

expo_summary <- expo_all |>
  pivot_longer(c(pm25_lag0, temp_mean_lag0), names_to = "exposure", values_to = "x") |>
  summarise(n = n(), mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
            p25 = quantile(x, .25, na.rm = TRUE), median = median(x, na.rm = TRUE),
            p75 = quantile(x, .75, na.rm = TRUE), min = min(x, na.rm = TRUE),
            max = max(x, na.rm = TRUE), .by = c(exposure, day)) |>
  arrange(exposure, day)
write_csv(expo_summary, file.path(OUT_DIR, "exposure_summary.csv"))
print(expo_summary, width = Inf)

# PM2.5 by calendar month ----
# Median and IQR as the headline (PM2.5 is right-skewed); mean and SD kept in the
# CSV for reference. Months in school-year order (Sep-Jun).
MONTH_LEVELS <- c(9:12, 1:6)

pm_month <- expo_all |>
  mutate(month = factor(lubridate::month(ccdate, label = TRUE, abbr = TRUE),
                        levels = lubridate::month(MONTH_LEVELS, label = TRUE))) |>
  summarise(n = n(), median = median(pm25_lag0),
            p25 = quantile(pm25_lag0, .25), p75 = quantile(pm25_lag0, .75),
            mean = mean(pm25_lag0), sd = sd(pm25_lag0),
            .by = c(day, month)) |>
  arrange(day, month)
write_csv(pm_month, file.path(OUT_DIR, "exposure_pm25_by_month.csv"))
print(pm_month, width = Inf)

# PM2.5 over time: by year (A) and by month (B), side by side ----
# Boxes across all case-day values; outliers dropped from the plot (thousands of
# points per group) but kept in the data.
pm_case <- filter(expo_all, case == 1) |>
  mutate(month = factor(lubridate::month(ccdate, label = TRUE, abbr = TRUE),
                        levels = lubridate::month(MONTH_LEVELS, label = TRUE)))
PM_LAB <- expression("PM"[2.5]~"on case days ("*mu*"g/m"^3*")")

# Median (IQR) on case days by calendar year and by the three study periods, for the
# results text (PM2.5 is right-skewed, so median and IQR, not mean and SD)
pm_year_summary <- bind_rows(
  pm_case |> mutate(group = as.character(year)),
  pm_case |> mutate(group = as.character(cut(year, c(2004, 2009, 2014, 2019),
                                            labels = names(PERIODS))))) |>
  summarise(n = n(), median = median(pm25_lag0), p25 = quantile(pm25_lag0, .25),
            p75 = quantile(pm25_lag0, .75), .by = group) |>
  arrange(group)
write_csv(pm_year_summary, file.path(OUT_DIR, "exposure_pm25_by_year.csv"))
print(pm_year_summary, n = Inf)

p_pm_year <- ggplot(pm_case, aes(factor(year), pm25_lag0)) +
  geom_boxplot(outliers = FALSE, fill = "grey85", linewidth = 0.4) +
  labs(x = NULL, y = PM_LAB) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
p_pm_month <- ggplot(pm_case, aes(month, pm25_lag0)) +
  geom_boxplot(outliers = FALSE, fill = "grey85", linewidth = 0.4) +
  labs(x = NULL, y = NULL) +
  theme_pub()
p_pm_time <- patchwork::wrap_plots(p_pm_year, p_pm_month, nrow = 1) +
  patchwork::plot_annotation(tag_levels = "A")
print(p_pm_time)
save_plot(p_pm_time, "exposure_pm25_by_year_month", OUT_DIR, width = 10, height = 4)

# Overall distribution (separate figure) ----
p_pm_dist <- ggplot(pm_case, aes(pm25_lag0)) +
  geom_histogram(bins = 60, fill = "grey60", colour = NA) +
  labs(x = PM_LAB, y = "Cases") +
  theme_pub()
print(p_pm_dist)
save_plot(p_pm_dist, "exposure_pm25_distribution", OUT_DIR, width = 5, height = 4)

## ===============================================
#' Maps of the building conditions ----
## ===============================================

# Block group mean of each condition over the cells with cases (flags: share of
# cells with the condition; counts: mean count), so a block group's value does
# not depend on how many cases it has. Non-NYC only (NYC is not in the sample, so
# it stays grey). Maps need little detail, so the boundaries are simplified.
bgs <- readRDS(here("data", "shape", "bg2010_ny.rds")) |>
  st_transform(4269) |>
  st_simplify(dTolerance = 0.002)   # degrees (~200 m)

bg_cond <- cases_c |>
  distinct(bg_id, age, sch_yr_end, across(all_of(ALL_VARS))) |>
  summarise(across(all_of(ALL_VARS), mean), .by = bg_id)

make_map <- \(vars, fill_label, limits) {
  d <- bg_cond |>
    pivot_longer(all_of(vars), names_to = "variable", values_to = "value") |>
    mutate(variable = factor(VAR_LABELS[variable], levels = unname(VAR_LABELS[vars])))
  bgs |>
    inner_join(d, by = "bg_id") |>
    ggplot() +
    geom_sf(aes(fill = value), colour = NA) +
    facet_wrap(vars(variable), nrow = 2) +
    scale_fill_viridis_c(option = "magma", direction = -1, limits = limits,
                         name = fill_label, na.value = "grey85") +
    theme_void() +
    theme(strip.text = element_text(face = "bold"), legend.position = "bottom")
}
map_flags <- make_map(EM_VARS, "Share of school-years with the condition", c(0, 1))
map_counts <- make_map(COUNT_VARS, "Mean count (0-4)", NULL)
print(map_flags)
save_plot(map_flags, "map_conditions_flags", OUT_DIR, width = 10, height = 7)
save_plot(map_counts, "map_conditions_counts", OUT_DIR, width = 10, height = 4.5)

## ===============================================
#' Supplement: inpatient stays admitted through the ED ----
## ===============================================

# emerg_admit_ind is "Y" when the inpatient stay came through the ED (the
# inpatient file only; NA otherwise). The ED and inpatient files were
# deduplicated separately, so such a stay can also be an ED visit. This counts
# how many analytic inpatient cases that is, overall, by year and by diagnosis,
# so the manuscript can state the size of the overlap.
ed_admit <- cases |>
  filter(inpt == 1) |>
  mutate(from_ed = emerg_admit_ind %in% "Y")
if (!any(ed_admit$from_ed)) {
  warning("No inpatient case has emerg_admit_ind = 'Y': check the column in analytic_aim2")
}

ed_summary <- \(d, by = NULL) {
  summarize(d, n_inpatient = n(), n_from_ed = sum(from_ed),
            .by = if (!is.null(by)) all_of(by))
}
ed_admit_tab <- bind_rows(
  ed_summary(ed_admit) |> mutate(group = "All", level = "All"),
  ed_summary(ed_admit, "year") |> arrange(year) |>
    mutate(group = "Year", level = as.character(year)) |> select(-year),
  ed_summary(ed_admit, "dx_group") |>
    mutate(group = "Diagnosis", level = dx_group) |> select(-dx_group)
) |>
  mutate(pct_from_ed = round(100 * n_from_ed / n_inpatient, 1)) |>
  relocate(group, level)
print(ed_admit_tab, n = Inf)
write_csv(ed_admit_tab, file.path(OUT_DIR, "supp_inpatient_admitted_from_ed.csv"))

## ===============================================
#' Supplement: diagnosis by age and over time ----
## ===============================================

dx_levels <- names(DX_GROUPS)

# By age: share of each visit type's cases ----
# Proportions within an age (stacked to 100%) so the mix is comparable across
# ages with very different case counts; counts are in the CSV.
dx_age <- by_visit(filter(cases, !is.na(dx_group))) |>
  count(visit, age, dx_group, name = "n") |>
  mutate(pct = 100 * n / sum(n), .by = c(visit, age),
         dx_group = factor(dx_group, levels = dx_levels),
         visit = factor(visit, levels = VISITS))
write_csv(dx_age, file.path(OUT_DIR, "supp_dx_by_age.csv"))

p_dx_age <- ggplot(dx_age, aes(age, pct, fill = dx_group)) +
  geom_col(width = 0.9) +
  facet_wrap(vars(visit), nrow = 1) +
  scale_fill_manual(values = pub_colors(length(dx_levels)), name = NULL) +
  scale_x_continuous(breaks = 5:17) +
  labs(x = "Age (years)", y = "% of visits") +
  theme_pub() +
  guides(fill = guide_legend(nrow = 2))
print(p_dx_age)
save_plot(p_dx_age, "supp_dx_by_age", OUT_DIR, width = 10, height = 4.5)

## Same plot with case counts on y ----
# Companion to the % version: shows how many visits sit behind each age, which
# the 100% bars hide. Free y scales because ED visits far outnumber inpatient stays.
p_dx_age_n <- ggplot(dx_age, aes(age, n, fill = dx_group)) +
  geom_col(width = 0.9) +
  facet_wrap(vars(visit), nrow = 1, scales = "free_y") +
  scale_fill_manual(values = pub_colors(length(dx_levels)), name = NULL) +
  scale_x_continuous(breaks = 5:17) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Age (years)", y = "Cases") +
  theme_pub() +
  guides(fill = guide_legend(nrow = 2))
print(p_dx_age_n)
save_plot(p_dx_age_n, "supp_dx_by_age_n", OUT_DIR, width = 10, height = 4.5)

# Over time: cases per calendar year ----
# September-June only, so every year has the same ten months. Free y scales: ED
# visits outnumber inpatient stays about 15 to 1. Diagnosis coding changes from
# ICD-9 to ICD-10 in October 2015, so a step in 2015-2016 can be coding, not disease.
dx_year <- by_visit(filter(cases, !is.na(dx_group))) |>
  count(visit, year, dx_group, name = "n") |>
  mutate(dx_group = factor(dx_group, levels = dx_levels),
         visit = factor(visit, levels = VISITS))
write_csv(dx_year, file.path(OUT_DIR, "supp_dx_by_year.csv"))

p_dx_year <- ggplot(dx_year, aes(year, n, colour = dx_group)) +
  geom_line() + geom_point(size = 1.2) +
  geom_vline(xintercept = 2015.75, linetype = "dotted", colour = "grey40") +
  facet_wrap(vars(visit), nrow = 1, scales = "free_y") +
  scale_colour_manual(values = pub_colors(length(dx_levels)), name = NULL) +
  labs(x = NULL, y = "Cases (September-June)",
       caption = "Dotted line: ICD-9 to ICD-10 transition (October 2015).") +
  theme_pub() +
  guides(colour = guide_legend(nrow = 2))
print(p_dx_year)
save_plot(p_dx_year, "supp_dx_by_year", OUT_DIR, width = 10, height = 4.5)

## Share of cases by diagnosis group, per year ----
# Same data as above as a % of the visit type's cases that year, so a change in the
# mix is not hidden by a change in the total (e.g. influenza grows while asthma and pneumonia shrink as shares). ED visits (A, squares)
# and hospitalizations (B, diamonds) side by side, colours as in the other diagnosis
# plots. No ICD-transition line: the shift is gradual, not a step in 2015-2016.
dx_year_pct <- dx_year |>
  filter(visit != "All visits") |>
  mutate(pct = 100 * n / sum(n), .by = c(visit, year))
write_csv(dx_year_pct, file.path(OUT_DIR, "supp_dx_share_by_year.csv"))

dx_cols <- set_names(pub_colors(length(dx_levels)), dx_levels)
dx_share_plot <- function(v, title, tag) {
  ggplot(filter(dx_year_pct, visit == v), aes(year, pct, colour = dx_group)) +
    geom_line() +
    geom_point(shape = VISIT_SHAPES[[v]], size = 2.2) +
    scale_colour_manual(values = dx_cols, name = NULL) +
    scale_x_continuous(breaks = seq(2005, 2019, 2)) +
    labs(x = NULL, y = "% of cases", title = title, tag = tag) +
    theme_pub() +
    # one legend for both panels is drawn by hand below
    theme(legend.position = "none", plot.title = element_text(face = "bold"))
}

# Legend as its own panel (as in Figure 1 / 2): visit-type shapes, then the diagnosis
# colours, left-aligned in two rows
dx_leg_keys <- tibble(
  label = dx_levels, colour = unname(dx_cols),
  x = c(3.5, 3.5, 7.5, 7.5, 11.5), y = c(2, 1, 2, 1, 2))
dx_leg_shapes <- tibble(label = c("ED visits", "Hospitalizations"),
                        shape = unname(VISIT_SHAPES[c("ED visits", "Inpatient")]),
                        x = 0, y = c(2, 1))
dx_legend <- ggplot() +
  geom_segment(data = dx_leg_keys, aes(x = x - 0.3, xend = x + 0.3, y = y, yend = y, colour = colour)) +
  geom_point(data = dx_leg_keys, aes(x, y, colour = colour), shape = 16, size = 3) +
  geom_text(data = dx_leg_keys, aes(x + 0.5, y, label = label), hjust = 0, size = 3.9) +
  geom_segment(data = dx_leg_shapes, aes(x = x - 0.3, xend = x + 0.3, y = y, yend = y)) +
  geom_point(data = dx_leg_shapes, aes(x, y, shape = shape), size = 3) +
  geom_text(data = dx_leg_shapes, aes(x + 0.5, y, label = label), hjust = 0, size = 3.9) +
  scale_colour_identity() + scale_shape_identity() +
  scale_x_continuous(limits = c(-0.5, 15.5), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 2.5), expand = c(0, 0)) +
  theme_void()

p_dx_share <- patchwork::wrap_plots(
  patchwork::wrap_plots(dx_share_plot("ED visits", "ED visits", "A"),
                        dx_share_plot("Inpatient", "Hospitalizations", "B"), nrow = 1),
  dx_legend, ncol = 1, heights = c(1, 0.16))
print(p_dx_share)
save_plot(p_dx_share, "supp_dx_share_by_year", OUT_DIR, width = 10, height = 5,
          formats = c("png", "pdf"))

## ===============================================
#' Supplement: PM2.5 at the school vs at home ----
## ===============================================

# The exposure is assigned at the child's home block group. If the school is
# somewhere else, how different is the PM2.5 there on the same day? Compare each
# case's home value with the value in the block group of the school assigned by
# method D (same date, lag 0), overall and by age and by how sure the assignment is.

# School block group ----
# School points (CCD latitude/longitude) into the 2010 block group polygons. Done
# on distinct coordinates, with s2 off (the polygons are not guaranteed valid on
# the sphere; the planar join is fine at this scale).
schools <- readRDS(here("data", "ccd", "ccd_schools.rds")) |>
  semi_join(case_schools, by = c("ncessch", "sch_yr_end")) |>
  select(ncessch, sch_yr_end, latitude, longitude) |>
  filter(!is.na(latitude), !is.na(longitude))

old_s2 <- sf_use_s2(FALSE)
school_bg <- schools |>
  distinct(latitude, longitude) |>
  st_as_sf(coords = c("longitude", "latitude"), crs = 4269, remove = FALSE) |>
  st_join(select(st_transform(readRDS(here("data", "shape", "bg2010_ny.rds")), 4269), school_bg_id = bg_id),
          join = st_within) |>
  st_drop_geometry()
sf_use_s2(old_s2)

schools <- schools |>
  left_join(school_bg, by = c("latitude", "longitude")) |>
  select(ncessch, sch_yr_end, school_bg_id)
message(sum(is.na(schools$school_bg_id)), " of ", nrow(schools),
        " school-years fall outside every block group")

# Each case's assigned school, its block group, and the confidence of the link ----
# Building match: values come from matched buildings, not a campus-level link
# (campus_link_share = 0); district: block group almost entirely inside the
# serving district (overlap > 95%) with no fallback; de facto: only one school
# enrols that age in the district (as in 07_sensitivity.R).
home_school <- cases |>
  select(stratum_id, ccdate, bg_id, age, sch_yr_end, year, pm25_lag0, campus_link_share) |>
  left_join(crosswalk, by = c("bg_id", "age", "sch_yr_end")) |>
  left_join(schools, by = c("ncessch", "sch_yr_end")) |>
  mutate(
    age_band = cut(age, c(-Inf, 10, 13, Inf), labels = names(AGE_BANDS)),
    building_match = if_else(campus_link_share %in% 0, "Matched building", "Campus-level link"),
    district = if_else(overlap_flag %in% "Excellent" & !district_fallback,
                       "High-confidence district", "Other district assignment"),
    defacto = if_else(defacto %in% TRUE, "One school for the age", "Several schools"),
    same_bg = bg_id == school_bg_id
  )

# PM2.5 at the school block group on the case date ----
# One year of the exposure files at a time (they are large); only the block
# groups and dates of the cases are kept.
pm_school <- map(sort(unique(home_school$year)), \(y) {
  need <- filter(home_school, year == y, !is.na(school_bg_id))
  lookup <- open_dataset(file.path(EXPOSURE_PATH, "pm25")) |>
    filter(year == y) |>
    select(block_group, date, pm25_lag0) |>
    collect() |>
    as_tibble() |>
    transmute(school_bg_id = as.character(block_group), ccdate = as.Date(date),
              pm25_school = pm25_lag0) |>
    semi_join(need, by = c("school_bg_id", "ccdate"))
  left_join(need, lookup, by = c("school_bg_id", "ccdate"))
}) |>
  list_rbind() |>
  filter(!is.na(pm25_school))

## ===============================================
#' Building conditions vs PM2.5 at the school ----
## ===============================================

# Do the conditions track with PM2.5? Spearman among the ten conditions, building
# age and the annual mean PM2.5 at the school's block group.
# Unit: a school in a survey year (2005, 2010, 2015), so each school counts once per
# wave and not by its number of cases, and the condition is the one actually
# surveyed that year (no values filled from another wave). PM2.5 is the mean over
# that calendar year at the school's block group, so it is a place measure, not
# a day-to-day one. A school appears in up to three waves, so rows are not
# independent: that does not bias the correlation, but no confidence intervals are
# given. For two 0/1 flags Spearman is the phi coefficient (ranks of a binary
# variable are just two values, so it equals the Pearson correlation of the flags),
# so one measure covers flag x flag, flag x count and count x count; with age or
# PM2.5 it is a rank correlation (do older buildings, or schools in dirtier air,
# have more problems?). Several conditions measure similar things (e.g. any water
# intrusion vs mold / water damage), which matters when reading the effect
# modification tests as separate (the combined flags are made from them).
SURVEY_YEARS <- c(2005L, 2010L, 2015L)

## Annual mean PM2.5 at each school's block group ----
# One survey year of the exposure files at a time (they are large)
pm_annual <- map(SURVEY_YEARS, \(y) {
  need <- filter(schools, sch_yr_end == y, !is.na(school_bg_id))
  open_dataset(file.path(EXPOSURE_PATH, "pm25")) |>
    filter(year == y) |>
    select(block_group, pm25_lag0) |>
    collect() |>
    as_tibble() |>
    mutate(school_bg_id = as.character(block_group)) |>
    semi_join(need, by = "school_bg_id") |>
    summarise(pm25_annual = mean(pm25_lag0, na.rm = TRUE), .by = school_bg_id) |>
    mutate(sch_yr_end = y)
}) |>
  list_rbind()

## School x survey year table ----
# Only observed values: a school-year whose conditions were filled from another
# wave is left out (its own survey values are missing).
school_wave <- school_vals |>
  filter(sch_yr_end %in% SURVEY_YEARS,
         if_all(all_of(paste0(RAW_VARS, "_filled")), \(x) x == 0)) |>
  left_join(school_age, by = c("ncessch", "sch_yr_end")) |>
  left_join(schools, by = c("ncessch", "sch_yr_end")) |>
  left_join(pm_annual, by = c("school_bg_id", "sch_yr_end")) |>
  rename(pm25_school = pm25_annual)
message("School x survey-year rows: ", nrow(school_wave), " (",
        sum(!is.na(school_wave$pm25_school)), " with PM2.5; ",
        n_distinct(school_wave$ncessch), " schools)")

COR_VARS <- c(ALL_VARS, "building_age", "pm25_school")
cor_labels <- if_else(COR_VARS %in% COUNT_VARS, paste0(VAR_LABELS[COR_VARS], " (count)"),
                      unname(VAR_LABELS[COR_VARS]))
cor_labels[COR_VARS == "building_age"] <- "Building age (years)"
cor_labels[COR_VARS == "pm25_school"] <- "Annual PM2.5 at school block group"
cond_cor <- cor(school_wave[COR_VARS], method = "spearman", use = "pairwise.complete.obs")
dimnames(cond_cor) <- list(cor_labels, cor_labels)
write_csv(as_tibble(cond_cor, rownames = "condition"),
          file.path(OUT_DIR, "conditions_correlation.csv"))

# Lower triangle only (the matrix is symmetric); the diagonal (always 1) is dropped
p_cor <- cond_cor |>
  as_tibble(rownames = "x") |>
  pivot_longer(-x, names_to = "y", values_to = "rho") |>
  mutate(x = factor(x, levels = cor_labels), y = factor(y, levels = rev(cor_labels))) |>
  filter(match(y, cor_labels) > match(x, cor_labels)) |>   # below the diagonal
  ggplot(aes(x, y, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00",
                       limits = c(-1, 1), name = "Spearman") +
  labs(x = NULL, y = NULL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1),
        panel.grid.major.y = element_blank(), legend.position = "right",
        legend.title = element_text())
print(p_cor)
save_plot(p_cor, "conditions_correlation", OUT_DIR, width = 8.5, height = 7)

# Correlation by group ----
# Pearson r and the mean absolute difference (ug/m3). The correlation is high
# mostly because PM2.5 moves together across the state from day to day; the
# difference says how much the school's own value would change the exposure.
# 95% CI for r by the Fisher z transform. It treats cases as independent, which
# they are not (many share a block group and date), so the intervals are too
# narrow; with this many cases they are tiny either way.
compare_pm <- \(d) {
  r <- cor(d$pm25_lag0, d$pm25_school)
  z_se <- 1 / sqrt(nrow(d) - 3)
  tibble(
    n = nrow(d), pct_same_bg = 100 * mean(d$same_bg, na.rm = TRUE),
    r = r, r_lo = tanh(atanh(r) - 1.96 * z_se), r_hi = tanh(atanh(r) + 1.96 * z_se),
    mean_abs_diff = mean(abs(d$pm25_lag0 - d$pm25_school)),
    # school minus home: the spread the plot shows (5th, 25th, 50th, 75th, 95th)
    d_p05 = quantile(d$pm25_school - d$pm25_lag0, .05), d_p25 = quantile(d$pm25_school - d$pm25_lag0, .25),
    d_med = median(d$pm25_school - d$pm25_lag0), d_p75 = quantile(d$pm25_school - d$pm25_lag0, .75),
    d_p95 = quantile(d$pm25_school - d$pm25_lag0, .95),
    mean_home = mean(d$pm25_lag0), mean_school = mean(d$pm25_school)
  )
}

groups <- list(
  list(group = "All cases", level = "All cases", col = NULL),
  list(group = "Age", col = "age_band"),
  list(group = "Building match", col = "building_match"),
  list(group = "District assignment confidence", col = "district"),
  list(group = "Number of candidate schools in district", col = "defacto")
)
pm_compare <- map(groups, \(g) {
  if (is.null(g$col)) return(bind_cols(tibble(group = g$group, level = g$level), compare_pm(pm_school)))
  pm_school |>
    filter(!is.na(.data[[g$col]])) |>
    # factor groups (age band) keep their level order; nest() would otherwise list
    # them in order of first appearance in the data (Elementary, High, Middle)
    (\(d) if (is.factor(d[[g$col]])) arrange(d, .data[[g$col]]) else d)() |>
    nest(.by = all_of(g$col)) |>
    mutate(res = map(data, compare_pm)) |>
    transmute(group = g$group, level = as.character(.data[[g$col]]), res) |>
    unnest(res)
}) |>
  list_rbind()
write_csv(pm_compare, file.path(OUT_DIR, "supp_pm_school_vs_home.csv"))
print(pm_compare, width = Inf)

# Difference plot ----
# School minus home PM2.5 on the same day, one box per group (box = middle half,
# whiskers = 5th to 95th percentile). A correlation near 1 can hide a shift or a
# spread of a few ug/m3; the difference shows it in the exposure's own units. The
# correlations (with CIs) are in the CSV.
# Facet titles above the panels (facet_wrap), one panel per grouping
p_pm_cor <- pm_compare |>
  mutate(group = factor(group, levels = unique(group)),
         label = paste0(level, " (n = ", fmt_n(n), ")"),
         label = factor(label, levels = rev(unique(label)))) |>
  ggplot(aes(y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(aes(xmin = d_p05, xlower = d_p25, xmiddle = d_med, xupper = d_p75, xmax = d_p95),
               stat = "identity", width = 0.5, fill = "grey85") +
  facet_wrap(vars(group), ncol = 1, scales = "free_y") +
  # whole numbers labelled, half steps (-0.5, 0.5, 1.5, ...) as fainter lines
  scale_x_continuous(breaks = scales::breaks_width(1), minor_breaks = scales::breaks_width(0.5)) +
  labs(x = expression("Case-day PM"[2.5]~"("*mu*"g/m"^3*"), assigned school BG minus residential BG"), y = NULL) +
  theme_pub() +
  theme(panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.3),
        panel.grid.minor.x = element_line(colour = "grey94", linewidth = 0.3))
print(p_pm_cor)
save_plot(p_pm_cor, "supp_pm_school_vs_home_difference", OUT_DIR, width = 8, height = 9)

# Scatter  ----
p_pm_scatter <- pm_school |>
  ggplot(aes(pm25_lag0, pm25_school)) +
  geom_bin2d(bins = 80) +
  geom_abline(colour = "grey30", linetype = "dashed") +
  scale_fill_viridis_c(trans = "log10", name = "Cases") +
  labs(x = expression("PM"[2.5]~"at home ("*mu*"g/m"^3*")"),
       y = expression("PM"[2.5]~"at school ("*mu*"g/m"^3*")")) +
  theme_pub() +
  theme(legend.position = "right", legend.title = element_text())
print(p_pm_scatter)
save_plot(p_pm_scatter, "supp_pm_school_vs_home_scatter", OUT_DIR, width = 5.5, height = 4.5)


## ===============================================
#' Public school share of children (ACS) ----
## ===============================================

# How much of the child population can the public-school linkage reach? Share of
# children ages 5-17 in public school, non-NYC NYS, from the ACS (table B14003), for
# all districts and for closed- vs open-enrollment districts. Needs internet and a
# Census API key (CENSUS_API_KEY; tidycensus::census_api_key(install = TRUE)), unlike
# the rest of this script, so the pull is skipped when its output already exists. Set
# PS_REPULL <- TRUE to pull again. Reads data/ccd/ccd_schools.rds and
# data/ccd/district_open_enrollment.rds (run 00c_clean_open_enrollment.R first).
PS_REPULL <- FALSE
PS_DIR <- file.path(OUT_DIR, "public_school_share")
PS_FILES <- file.path(PS_DIR, c("public_school_share.csv", "public_school_share_pooled.csv"))

if (!PS_REPULL && all(file.exists(PS_FILES))) {
  message("Public school share already made (PS_REPULL <- TRUE to pull again): ", PS_DIR)
  ps_pooled <- read_csv(PS_FILES[2], show_col_types = FALSE)
  print(ps_pooled, width = Inf)
} else {
  stopifnot("set CENSUS_API_KEY first (tidycensus::census_api_key(install = TRUE))" =
              nzchar(Sys.getenv("CENSUS_API_KEY")))
  dir.create(PS_DIR, recursive = TRUE, showWarnings = FALSE)

  ## Settings ----
  # ACS 5-year files are the earliest source that covers rural counties and districts
  # (1-year files skip areas under 65,000 people). 2009 is the first 5-year release
  # (2005-2009), so use one window per study period, matching the three BCS periods.
  ACS_END <- c("2005-2009" = 2009, "2010-2014" = 2014, "2015-2019" = 2019)
  AGE_GROUPS <- c("5 to 9 years", "10 to 14 years", "15 to 17 years")  # together = ages 5-17
  NYC_COUNTIES <- c("36005", "36047", "36061", "36081", "36085")  # Bronx, Kings, NY, Queens, Richmond

  # NYC districts are dropped by the CCD's own NYC flag, not by name, so the same schools
  # are excluded here as in the rest of the project
  nyc_leaids <- readRDS(here("data", "ccd", "ccd_schools.rds")) |>
    filter(nyc == 1) |>
    distinct(leaid) |>
    pull(leaid)

  open_enroll <- readRDS(here("data", "ccd", "district_open_enrollment.rds")) |>
    select(leaid, sch_yr_end, open_enrollment)

  ## Pull B14003 ----
  # One pull = one ACS window x one geography, with the sex / school type / age pieces
  # parsed from the variable label (labels differ in punctuation across years, so match
  # on the words, not the exact string) and summed over sex.
  pull_b14003 <- function(end_year, geography) {
    labels <- tidycensus::load_variables(end_year, "acs5", cache = TRUE) |>
      filter(str_starts(name, "B14003_")) |>
      mutate(
        school_type = case_when(
          str_detect(label, "public school") ~ "public",
          str_detect(label, "private school") ~ "private",
          str_detect(label, "Not enrolled") ~ "not_enrolled"
        ),
        age_group = str_extract(label, str_c(AGE_GROUPS, collapse = "|"))
      ) |>
      filter(!is.na(school_type), !is.na(age_group)) |>
      select(variable = name, school_type, age_group)

    tidycensus::get_acs(geography = geography, table = "B14003", state = "NY",
                        year = end_year, survey = "acs5", cache_table = TRUE) |>
      inner_join(labels, by = "variable") |>
      summarise(estimate = sum(estimate), moe = tidycensus::moe_sum(moe, estimate),
                .by = c(GEOID, NAME, school_type, age_group)) |>
      mutate(period = names(ACS_END)[match(end_year, ACS_END)])
  }

  # Unified districts only: NYS has almost no separate elementary / secondary districts,
  # and adding them would count children twice (their areas overlap a unified or
  # secondary district's). The coverage check below compares against the county total.
  ps_counties <- imap(ACS_END, \(y, p) pull_b14003(y, "county")) |>
    list_rbind() |>
    filter(!GEOID %in% NYC_COUNTIES)

  ps_districts <- imap(ACS_END, \(y, p) pull_b14003(y, "school district (unified)")) |>
    list_rbind() |>
    filter(!GEOID %in% nyc_leaids)

  ## Closed- vs open-enrollment districts ----
  # A district is "closed" in a window if it reports no school choice in every year of the
  # window where it has a value, "open" if any year reports choice. Windows, not single
  # years, because an ACS 5-year estimate averages over its years. The sensitivity
  # analysis (07_sensitivity.R) uses the case's own school-year; this is the window version.
  # Districts with no value in any year of the window are "unknown".
  enroll_window <- imap(ACS_END, \(y, p) {
    open_enroll |>
      filter(sch_yr_end %in% (y - 3):(y + 1)) |>  # school years ending within the window's years
      summarise(
        enrollment = case_when(
          all(is.na(open_enrollment)) ~ "unknown",
          any(open_enrollment %in% "Y") ~ "open",
          .default = "closed"
        ),
        .by = leaid
      ) |>
      mutate(period = p)
  }) |>
    list_rbind()

  ps_districts <- left_join(ps_districts, enroll_window,
                            by = c("GEOID" = "leaid", "period")) |>
    mutate(enrollment = coalesce(enrollment, "unknown"))

  ## Percent public ----
  # Two ways: of all children (public + private + not enrolled, which includes
  # home-schooled children) and of enrolled children only. The first matches the case
  # population (every school-age child could be a case); the second is the share of
  # school attenders. ACS counts charter schools as public; the linkage here does not
  # (charter schools are dropped in 00_get_federal_school_data.R), so these shares are a
  # slight upper bound for the linkable population.
  summarise_share <- function(d, scope) {
    d |>
      summarise(estimate = sum(estimate), moe = tidycensus::moe_sum(moe, estimate),
                .by = c(period, school_type, age_group)) |>
      bind_rows(
        summarise(d, estimate = sum(estimate), moe = tidycensus::moe_sum(moe, estimate),
                  .by = c(period, school_type)) |>
          mutate(age_group = "5 to 17 years")
      ) |>
      pivot_wider(names_from = school_type, values_from = c(estimate, moe)) |>
      mutate(
        n_children = estimate_public + estimate_private + estimate_not_enrolled,
        n_enrolled = estimate_public + estimate_private,
        moe_children = sqrt(moe_public^2 + moe_private^2 + moe_not_enrolled^2),
        pct_public_of_children = 100 * estimate_public / n_children,
        pct_public_of_children_moe = 100 * tidycensus::moe_prop(estimate_public, n_children,
                                                                moe_public, moe_children),
        pct_public_of_enrolled = 100 * estimate_public / n_enrolled,
        scope = scope
      ) |>
      select(scope, period, age_group, n_children, n_public = estimate_public,
             n_private = estimate_private, n_not_enrolled = estimate_not_enrolled,
             pct_public_of_children, pct_public_of_children_moe, pct_public_of_enrolled)
  }

  ps_share <- bind_rows(
    summarise_share(ps_counties, "All non-NYC NYS (counties)"),
    summarise_share(ps_districts, "All non-NYC NYS (districts)"),
    summarise_share(filter(ps_districts, enrollment == "closed"), "Closed-enrollment districts"),
    summarise_share(filter(ps_districts, enrollment == "open"), "Open-enrollment districts"),
    summarise_share(filter(ps_districts, enrollment == "unknown"), "Enrollment status unknown")
  ) |>
    mutate(across(starts_with("pct_"), \(x) round(x, 1))) |>
    arrange(scope, period, age_group)

  ## Pooled summary table ----
  # One row per scope across all three windows (2005-2019), ages 5-17: counts are summed
  # over the windows (child-years, not distinct children), so each window counts in
  # proportion to its size. No margin of error: the per-window MOEs are in
  # public_school_share.csv. Districts, not counties, are the non-NYC total because the
  # closed / open split is made on districts; the two totals agree.
  SUMMARY_SCOPES <- c("All non-NYC NYS (districts)", "Closed-enrollment districts",
                      "Open-enrollment districts", "Enrollment status unknown")

  ps_pooled <- ps_share |>
    filter(age_group == "5 to 17 years", scope %in% SUMMARY_SCOPES) |>
    summarise(across(c(n_children, n_public, n_private, n_not_enrolled), sum),
              .by = scope) |>
    mutate(
      pct_public_of_children = round(100 * n_public / n_children, 1),
      pct_public_of_enrolled = round(100 * n_public / (n_public + n_private), 1),
      scope = factor(scope, levels = SUMMARY_SCOPES)
    ) |>
    arrange(scope) |>
    mutate(scope = as.character(scope))
  print(ps_pooled, width = Inf)

  ## Check ----
  # The county and district totals should agree (every child lives in one county and one
  # unified district); a gap means districts are missing or double counted
  ps_coverage <- ps_share |>
    filter(age_group == "5 to 17 years", str_detect(scope, "^All")) |>
    select(scope, period, n_children) |>
    pivot_wider(names_from = scope, values_from = n_children) |>
    mutate(district_to_county = `All non-NYC NYS (districts)` / `All non-NYC NYS (counties)`)
  print(ps_coverage)

  write_csv(ps_share, PS_FILES[1])
  write_csv(ps_pooled, PS_FILES[2])
}
