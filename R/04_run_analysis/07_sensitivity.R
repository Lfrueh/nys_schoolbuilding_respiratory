#' Sensitivity analyses of the primary effect modification result (method D,
#' school-year months, all respiratory visits): each scenario changes one thing
#' (confidence of the building match or district assignment, enrollment type,
#' assignment method, months, calendar period, filled building values, model
#' specification and the variance clustering: county vs district) and
#' refits the PM2.5 main effect and the effect modification by every building
#' condition, for all visits, ED visits and inpatient.
#' Run after 05_effect_modification.R; needs the encrypted drive mounted.
#' Output: results/analytic/sensitivity/ (CSVs; forest plots are made in
#' 12_make_sensitivity_plots.R)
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
source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "analysis_run.R"))
source(here("R", "00_helper_functions", "building_conditions.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
SPEC_DIR <- here("results", "analytic", "model_building")
OUT_DIR <- here("results", "analytic", "sensitivity")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pm_spec <- load_model_spec("pm25", SPEC_DIR)   # temperature-adjusted
print_model_spec(pm_spec, interaction = TRUE)   # prints the model this script runs

# The two combined flags (any moisture-related, any ventilation-related condition;
# names and order: building_conditions.R) are tested in every scenario. The single
# conditions and counts are left to the primary analysis (05). Method A gives
# floor-area shares, for which the combined flags are not defined, so there the five
# single conditions are fitted (BC_BASE_BINARY) and the counts are not.
EM_VARS <- BC_STRATA
COUNT_VARS <- character()
VAR_LABELS <- BC_LABELS
CONT_STEP <- 0.1   # share methods (A): ratio of RRs per +0.10

# Lag windows ----
# with_lags() gives the saved specification a lag window of 0 to n days: the PM2.5
# lags and the temperature lags (the adjustment) move together. analytic_aim2
# holds lags 0-14 (MAXLAG in 02_assign_exposures/01_create_lagged_exposures.R),
# so 14 is the longest window; rebuild with a larger MAXLAG to go further.
lag_cols <- \(cols, n) paste0(sub("[0-9]+$", "", cols[1]), 0:n)
with_lags <- \(spec, n) {
  spec$lag_cols <- lag_cols(spec$lag_cols, n)
  spec$adjust <- map(spec$adjust, \(a) modifyList(a, list(lag_cols = lag_cols(a$lag_cols, n))))
  spec
}
LONG_LAG <- 14
long_spec <- with_lags(pm_spec, LONG_LAG)
long_cols <- c(long_spec$lag_cols, unlist(map(long_spec$adjust, "lag_cols")))

## ===============================================
#' Scenarios ----
## ===============================================

# Each scenario: label; `load` = arguments that change how the data are built
# (method, months, building dataset); `keep` = rows kept (all variables);
# `keep_var` = rows kept per building condition (filled values); `context` =
# needs the school crosswalk columns (district confidence, open enrollment).
base_load <- list(methods = "D", binary_methods = "D", months = "school_year")
# `model_lags`: lag window of the model (NULL = the saved specification's)
# `edit_spec`: function that changes the saved specification (e.g. the temperature
# adjustment or the PM2.5 lag-response); all model-specification scenarios below
# use the primary data and rows, so only the model differs.
scn <- function(label, load = list(), keep = identity, keep_var = NULL,
                context = FALSE, share = FALSE, model_lags = NULL, edit_spec = NULL) {
  list(label = label, load = modifyList(base_load, load), keep = keep,
       keep_var = keep_var, context = context, share = share,
       model_lags = model_lags, edit_spec = edit_spec)
}

filled_cols <- paste0(BC_RAW, "_filled")   # the derived flags get theirs in build_data()

SCENARIOS <- list(
  scn("Primary model"),

  # Confidence of the links ----
  # Building match: a cell's value comes from matched buildings, not from a
  # campus-level link (campus_link_share = 0). This is a proxy: the building-
  # to-school match score is not carried to the analytic data.
  scn("High-confidence building match",
      load = list(bcs_extra = "campus_link_share"),
      keep = \(d) filter(d, campus_link_share__D %in% 0)),
  # District: block group almost entirely inside the serving district
  # (overlap > 95%) and no fallback to a second district
  scn("High-confidence district assignment", context = TRUE,
      keep = \(d) filter(d, overlap_flag == "Excellent", !district_fallback)),
  scn("Closed enrollment districts only", context = TRUE,
      keep = \(d) filter(d, open_enrollment == "N")),
  # De facto assignment: the serving district has only one school enrolling that
  # age in that year (n_candidates == 1 in the crosswalk), so the child's school
  # is known without a matching rule. Methods A, C and D then agree.
  scn("De facto assignments only (one school for the age)", context = TRUE,
      keep = \(d) filter(d, defacto %in% TRUE)),

  # Assignment method ----
  scn("Method A (district enrollment-weighted)",
      load = list(methods = "A", binary_methods = character()), share = TRUE),
  scn("Assign nearest school",
      load = list(methods = "C", binary_methods = "C")),

  # Months and calendar period ----
  scn("All months (incl. July-August)", load = list(months = "all")),
  # Weekday cases only: PM2.5 is residential and the modifier is the school, so
  # cases on a weekend (no school that day) may blur the contrast. Sets are matched
  # on weekday, so dropping weekend cases drops whole sets. wday(): 1 = Sunday,
  # 7 = Saturday. This is not a clean school-exposure test: the lag window of a
  # weekday case still covers the weekend before it, and a weekend case is still
  # exposed to the school week before it, so it is read as a robustness check.
  # School holidays are not removed (no holiday calendar).
  scn("Weekday cases only (no weekends)",
      keep = \(d) filter(d, !lubridate::wday(ccdate) %in% c(1, 7))),
  scn("2005-2009", keep = \(d) filter(d, lubridate::year(ccdate) %in% 2005:2009)),
  scn("2010-2014", keep = \(d) filter(d, lubridate::year(ccdate) %in% 2010:2014)),
  scn("2015-2019", keep = \(d) filter(d, lubridate::year(ccdate) %in% 2015:2019)),

  # Lag window ----
  # Lags 0-14 against the primary 0-6, both fitted on the same rows (those with
  # all the lags of PM2.5 and temperature), so the two are comparable. The long
  # window uses the same lag-response (natural spline, 3 df) over more lags.
  scn(paste0("Lags 0-6, rows with lags to ", LONG_LAG),
      load = list(lag_max = LONG_LAG),
      keep = \(d) d[stats::complete.cases(d[long_cols]), ]),
  scn(paste0("Lags 0-", LONG_LAG),
      load = list(lag_max = LONG_LAG), model_lags = LONG_LAG,
      keep = \(d) d[stats::complete.cases(d[long_cols]), ]),

  # Model specification ----
  # Is the conclusion sensitive to how PM2.5 lags and temperature are modelled?
  scn("No temperature adjustment",
      edit_spec = \(sp) { sp$adjust <- NULL; sp }),
  scn("Variance not clustered by county",
      edit_spec = \(sp) { sp$cluster <- NULL; sp }),
  # Cluster by the serving school district (leaid, from the method D crosswalk)
  # instead of county. The modifier is a school-level value, so districts are
  # closer to its level than counties; counties allow correlation across districts
  # (shared PM2.5 and weather), districts do not. Cases without a district are left out.
  scn("Variance clustered by district (not county)", context = TRUE,
      keep = \(d) filter(d, !is.na(leaid)),
      edit_spec = \(sp) { sp$cluster <- "leaid"; sp }),
  # "integer" = one free coefficient per lag (unconstrained distributed lag)
  scn("Unconstrained lag-response (linear exposure)",
      edit_spec = \(sp) { sp$arglag <- list(fun = "integer"); sp }),
  # The best-AIC model of 03_model_building (pw3 exposure-response with a 2nd
  # degree polynomial lag-response); its knots come from the saved knot search
  scn("Best-AIC model (piecewise exposure, poly 2 lags)",
      edit_spec = \(sp) {
        knots <- read_csv(file.path(SPEC_DIR, "PM_knot_search_3knots.csv"),
                          show_col_types = FALSE)$knots[1]
        sp$argvar <- knot_spec(knots)
        sp$arglag <- list(fun = "poly", degree = 2)
        sp }),

  # Filled values ----
  # Building values carried over from another survey wave are left out, one
  # condition at a time (each has its own filled indicator)
  scn("Observed BCS values only (no filled)",
      load = list(bcs_extra = filled_cols),
      keep_var = \(d, var) filter(d, .data[[paste0(var, "_filled__D")]] %in% 0))
)

## ===============================================
#' Fit ----
## ===============================================

# Build one scenario's data ----
# The same steps as 05_effect_modification.R (read exposures, join the building
# conditions of the scenario's method, cut single-school methods to 0/1), with
# what a scenario can change as arguments: method, months, building dataset and
# extra building columns. `context` adds the crosswalk columns (as in 06).
BINARY_CUT <- 0.5
build_data <- function(load, context = FALSE) {
  method <- load$methods
  # lag columns to read: the specification's, or out to load$lag_max
  sp <- if (is.null(load$lag_max)) pm_spec else with_lags(pm_spec, load$lag_max)
  expo <- open_dataset(AIM2_PATH) |>
    select(stratum_id, case, ccdate, county_fips, resp_group, inpt, bg_id, age,
           all_of(sp$lag_cols),
           # unname(): a named all_of() in select() would rename the columns
           all_of(unname(unlist(map(sp$adjust, "lag_cols"))))) |>
    collect() |>
    as_tibble() |>
    # age is stored as text in the analytic data; the crosswalk joins on integer age
    mutate(age = as.integer(age)) |>
    filter(!is.na(pm25_lag0))
  if (load$months == "school_year") {
    expo <- filter(expo, !lubridate::month(ccdate) %in% c(7, 8))
  }

  vars <- c(BC_RAW, load$bcs_extra)
  mods <- open_dataset(load$bcs_path %||% BCS_PATH) |>
    filter(bcs_method == method) |>
    select(stratum_id, ccdate, all_of(vars)) |>
    collect() |>
    as_tibble() |>
    rename_with(\(x) paste0(x, "__", method), -c(stratum_id, ccdate))
  dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
  stopifnot(nrow(dat) == nrow(expo))

  # Single-school methods (C, D) to 0/1, with the defect flag and the combined flags
  # derived (and their "filled" indicators when the filled columns are loaded);
  # shares (A) and counts stay as they are
  if (length(load$binary_methods)) {
    dat <- add_condition_flags(dat, method, BINARY_CUT,
                               filled = all(filled_cols %in% load$bcs_extra))
  }

  # One sample for all conditions. Method D's missing sets are already dropped when
  # the analytic data are built (01_build_analytic_dataset.R); this also covers the
  # other methods, whose conditions can be missing in other sets
  dat <- filter(dat, if_all(all_of(paste0(BC_RAW, "__", method)),
                            \(x) !is.na(x)))

  if (context) {
    dat <- dat |>
      mutate(sch_yr_end = pmin(lubridate::year(ccdate) +
                                 as.integer(lubridate::month(ccdate) >= 9), 2020L))
    cells <- open_dataset(here("data", "crosswalks", "D")) |>
      select(bg_id, age, sch_yr_end, leaid, overlap_flag, district_fallback, defacto) |>
      collect() |>
      as_tibble() |>
      mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end)) |>
      left_join(select(readRDS(here("data", "ccd", "district_open_enrollment.rds")),
                       leaid, sch_yr_end, open_enrollment),
                by = c("leaid", "sch_yr_end"))
    n_before <- nrow(dat)
    dat <- left_join(dat, cells, by = c("bg_id", "age", "sch_yr_end"))
    stopifnot(nrow(dat) == n_before)
  }
  dat
}

# Run one scenario ----
# Data are rebuilt only when the load arguments change (scenarios are ordered
# so scenarios that share them are adjacent); one dataset is held at a time.
last_key <- NULL
dat <- NULL

# Key for "is the data in memory the one this scenario needs?": the data settings
# plus the lag columns of the saved specification, so data built under an older
# specification (e.g. minimum instead of mean temperature) are never reused.
scenario_key <- \(s) {
  sp_cols <- c(pm_spec$lag_cols, unlist(map(pm_spec$adjust, "lag_cols")))
  paste(paste(deparse(s$load), collapse = ""), s$context,
        paste(sp_cols, collapse = ","))
}

run_scenario <- function(s) {
  message("Scenario: ", s$label)
  key <- scenario_key(s)
  if (!identical(key, last_key)) {
    dat <<- NULL
    gc()
    dat <<- build_data(s$load, s$context)
    last_key <<- key
  }
  # the model's columns must be in the data (stops with a clear message instead of
  # a failure in every model)
  needed <- c(pm_spec$lag_cols, unlist(map(pm_spec$adjust, "lag_cols")))
  missing_cols <- setdiff(needed, names(dat))
  if (length(missing_cols)) {
    stop("The data lack these columns of the saved specification: ",
         paste(missing_cols, collapse = ", "), ". Not in analytic_aim2: ",
         paste(setdiff(missing_cols, names(open_dataset(AIM2_PATH))), collapse = ", "),
         call. = FALSE)
  }
  method <- s$load$methods
  step <- if (s$share) CONT_STEP
  # shares (method A): single conditions only (the combined flags need 0/1 flags)
  em_vars <- if (length(s$load$binary_methods)) EM_VARS else BC_BASE_BINARY
  d <- s$keep(dat)
  # the model: the saved specification, or its lag window changed
  spec <- if (is.null(s$model_lags)) pm_spec else with_lags(pm_spec, s$model_lags)
  if (!is.null(s$edit_spec)) spec <- s$edit_spec(spec)
  if (!is.null(s$model_lags) || !is.null(s$edit_spec)) print_model_spec(spec, interaction = TRUE)

  main <- if (is.null(s$keep_var)) run_main_grid(d, spec)
  em <- if (is.null(s$keep_var)) {
    run_em_grid(d, spec, em_vars, method, count_vars = COUNT_VARS, step = step)
  } else {
    # Rows differ per building condition
    map(c(em_vars, COUNT_VARS), \(v) {
      dv <- s$keep_var(d, v)
      if (v %in% COUNT_VARS) {
        run_em_grid(dv, spec, character(), method, count_vars = v)
      } else {
        run_em_grid(dv, spec, v, method, step = step)
      }
    }) |>
      list_rbind()
  }
  list(main = if (!is.null(main)) mutate(main, scenario = s$label, .before = 1),
       em = mutate(em, scenario = s$label, .before = 1))
}

# Order by data key so the data are rebuilt as few times as possible
keys <- map_chr(SCENARIOS, scenario_key)
SCENARIOS <- SCENARIOS[order(match(keys, unique(keys)))]

results <- map(SCENARIOS, run_scenario)
main_all <- map(results, "main") |> compact() |> list_rbind()
em_all <- map(results, "em") |> list_rbind()

## ===============================================
#' Exports ----
## ===============================================

# Tables ----
scenario_levels <- map_chr(SCENARIOS, "label")
write_csv(main_all, file.path(OUT_DIR, "sensitivity_main_effects.csv"))
write_csv(em_all, file.path(OUT_DIR, "sensitivity_em_all_terms.csv"))
# A failed model is missing from the CSVs: stop and name it
stop_if_failures()

ratio_tab <- em_all |>
  tidy_ratio(VAR_LABELS, group_cols = c("scenario", "visit")) |>
  mutate(ratio_ci = fmt_rr(estimate, lo, hi), p = fmt_p(p_interaction))
write_csv(ratio_tab, file.path(OUT_DIR, "sensitivity_ratio_of_rrs.csv"))
print(ratio_tab |> select(scenario, visit, label, ratio_ci, p), n = 60)

# Forest plots are made from these CSVs in 12_make_sensitivity_plots.R
