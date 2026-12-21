#' Is the effect modification by building condition confounded by where the
#' school is? Building conditions differ by locale and district poverty, and so
#' may the PM2.5 effect (composition, baseline risk, care seeking). This refits the
#' primary interaction model with extra PM2.5 x locale and PM2.5 x district child
#' poverty terms and compares the ratio of rate ratios of each building condition
#' with the one from the same rows without them. Method D, school-year months,
#' all respiratory visits, ED visits and inpatient, the two combined flags.
#' Run after 05_effect_modification.R; needs the encrypted drive mounted.
#' Output: results/analytic/effect_modification/pm25_em_adjusted_for_context.csv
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

pm_spec <- load_model_spec("pm25")
print_model_spec(pm_spec, interaction = TRUE)

METHOD <- "D"
# Only the two combined flags (any moisture-related, any ventilation-related
# condition vs none; building_conditions.R), as in the stratified analyses.
EM_VARS <- BC_STRATA
VAR_LABELS <- BC_LABELS
BINARY_CUT <- 0.5

# Visit types: ED visits and inpatient (the "All visits" row is left out here)
VISITS_ADJ <- c("ED visits", "Inpatient")

## ===============================================
#' Data ----
## ===============================================

# Same data steps as 05 and 06 (cases and controls with exposures, method D
# building conditions, the crosswalk's locale and district child poverty)
temp_lag_cols <- unname(unlist(map(pm_spec$adjust, "lag_cols")))
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, inpt, bg_id, age,
         all_of(pm_spec$lag_cols), all_of(temp_lag_cols)) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age)) |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

mods <- open_dataset(BCS_PATH) |>
  filter(bcs_method == METHOD) |>
  select(stratum_id, ccdate, all_of(BC_RAW)) |>
  collect() |>
  as_tibble() |>
  rename_with(\(x) paste0(x, "__", METHOD), -c(stratum_id, ccdate))

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))
dat <- add_condition_flags(dat, METHOD, BINARY_CUT)
stopifnot(!anyNA(dat[paste0(EM_VARS, "__", METHOD)]))

# School crosswalk: locale and district child poverty of the assigned school
# (visits belong to the school year ending the next June from September on,
# capped at 2020, the last crosswalk year; as in 01 and 06)
dat <- dat |>
  mutate(sch_yr_end = pmin(lubridate::year(ccdate) +
                             as.integer(lubridate::month(ccdate) >= 9), 2020L))
cells <- open_dataset(here("data", "crosswalks", METHOD)) |>
  select(bg_id, age, sch_yr_end, ncessch) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end)) |>
  left_join(select(readRDS(here("data", "ccd", "ccd_school_covariates.rds")),
                   ncessch, sch_yr_end, locale_group, district_child_poverty),
            by = c("ncessch", "sch_yr_end")) |>
  select(-ncessch)
n_before <- nrow(dat)
dat <- left_join(dat, cells, by = c("bg_id", "age", "sch_yr_end"))
stopifnot(nrow(dat) == n_before)   # one crosswalk row per cell

## Adjustment terms ----
# Each category above the reference gets its own PM2.5 x indicator interaction.
# References: city (locale) and the lowest third of district child poverty (thirds
# of the cases' schools, as in 06). The choice of reference does not change the
# building condition's adjusted ratio (the same model, reparameterized).
pov_cuts <- quantile(dat$district_child_poverty[dat$case == 1], c(1 / 3, 2 / 3), na.rm = TRUE)
dat <- dat |>
  mutate(
    loc_suburb = as.numeric(locale_group == "suburb"),
    loc_town   = as.numeric(locale_group == "town"),
    loc_rural  = as.numeric(locale_group == "rural"),
    pov_mid    = as.numeric(district_child_poverty > pov_cuts[[1]] &
                              district_child_poverty <= pov_cuts[[2]]),
    pov_high   = as.numeric(district_child_poverty > pov_cuts[[2]])
  ) |>
  # keep NA where the school's locale or poverty is unknown
  mutate(across(c(loc_suburb, loc_town, loc_rural), \(x) if_else(is.na(locale_group), NA_real_, x)),
         across(c(pov_mid, pov_high), \(x) if_else(is.na(district_child_poverty), NA_real_, x)))
ADJ_COLS <- c("loc_suburb", "loc_town", "loc_rural", "pov_mid", "pov_high")

## ===============================================
#' Fit ----
## ===============================================

# For each visit type and condition, two models on the SAME rows (cases whose
# school has a locale and district poverty value), so any change in the ratio is
# due to the adjustment and not to a different sample:
#   unadjusted: PM2.5 x condition
#   adjusted:   PM2.5 x condition + PM2.5 x locale + PM2.5 x district poverty
# Locale and poverty are adjusted together (one adjusted model) to keep the
# number of long fits down.
fit_pair <- function(visit, var) {
  message("  ", visit, " / ", var)
  col <- paste0(var, "__", METHOD)
  d <- filter_visit(dat, visit)
  d <- d[stats::complete.cases(d[c(col, ADJ_COLS)]), ]
  m0 <- fit_cb_em(d, pm_spec, col)
  m1 <- fit_cb_em(d, pm_spec, c(col, ADJ_COLS))   # condition first: block 1
  bind_rows(
    em_ratio_block(m0, pm_spec$cen, pm_spec$per) |> mutate(model = "Unadjusted (same rows)"),
    em_ratio_block(m1, pm_spec$cen, pm_spec$per) |> mutate(model = "Adjusted for locale and poverty")
  ) |>
    mutate(visit = visit, variable = var, .before = 1)
}

# A failed model stops the script (a hole would make the comparison misleading)
res <- expand_grid(visit = VISITS_ADJ, var = EM_VARS) |>
  pmap(\(visit, var) fit_pair(visit, var)) |>
  list_rbind() |>
  mutate(label = VAR_LABELS[variable], ratio_ci = fmt_rr(estimate, lo, hi),
         p = fmt_p(p_interaction)) |>
  # BH within visit type and model (the two flags); 10_format_tables.R recomputes
  # the same adjustment from the raw p-values
  mutate(p_fdr = p.adjust(p_interaction, method = "BH"), .by = c(visit, model),
         p_fdr_fmt = fmt_p(p_fdr))

## ===============================================
#' Results ----
## ===============================================

write_csv(res, file.path(OUT_DIR, "pm25_em_adjusted_for_context.csv"))

# Side by side: ratio of rate ratios (95% CI) and p, without and with the
# adjustment, and the change on the log scale (positive = adjusted ratio larger)
comparison <- res |>
  select(visit, label, model, ratio_ci, p, p_fdr_fmt, estimate) |>
  pivot_wider(names_from = model, values_from = c(ratio_ci, p, p_fdr_fmt, estimate)) |>
  mutate(log_ratio_change = log(`estimate_Adjusted for locale and poverty`) -
           log(`estimate_Unadjusted (same rows)`)) |>
  select(visit, label,
         unadjusted = `ratio_ci_Unadjusted (same rows)`,
         adjusted = `ratio_ci_Adjusted for locale and poverty`,
         p_unadjusted = `p_Unadjusted (same rows)`,
         p_adjusted = `p_Adjusted for locale and poverty`,
         p_fdr_unadjusted = `p_fdr_fmt_Unadjusted (same rows)`,
         p_fdr_adjusted = `p_fdr_fmt_Adjusted for locale and poverty`,
         log_ratio_change)
print(comparison, n = Inf)
