#' Sensitivity analyses of the primary effect modification result (method D,
#' school-year months, all respiratory visits): each scenario changes one thing
#' (confidence of the building match or district assignment, enrollment type,
#' assignment method, months, calendar period, filled building values) and
#' refits the PM2.5 main effect and the effect modification by every building
#' condition, for all visits, ED visits and inpatient.
#' Run after 05_effect_modification.R; needs the encrypted drive mounted.
#' Output: results/analytic/sensitivity/ (CSVs and forest plots)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dlnm)
library(tidyverse)
library(here)
library(survival)
library(arrow)
library(ggtext)   # element_markdown(): bold primary analysis in axis labels

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "model_building.R"))
source(here("R", "00_helper_functions", "effect_modification.R"))
source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "analysis_run.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
SPEC_DIR <- here("results", "analytic", "model_building")
OUT_DIR <- here("results", "analytic", "sensitivity")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pm_spec <- load_model_spec("pm25", SPEC_DIR)   # temperature-adjusted
print_model_spec(pm_spec, interaction = TRUE)   # prints the model this script runs

EM_VARS <- c("water_intrusion_any", "mold_water_damage", "moisture_poor",
             "intake_hazard_any", "ventilation_poor_adj")
COUNT_VARS <- c("count_water_intrusion", "count_ventilation_faults")
VAR_LABELS <- c(
  water_intrusion_any = "Any water intrusion",
  mold_water_damage = "Mold / water damage",
  moisture_poor = "Poor moisture rating",
  intake_hazard_any = "Air intake hazard",
  ventilation_poor_adj = "Poor ventilation rating",
  count_water_intrusion = "Water intrusion issues",
  count_ventilation_faults = "Ventilation faults"
)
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

filled_cols <- paste0(c(EM_VARS, COUNT_VARS), "_filled")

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

  vars <- c(EM_VARS, COUNT_VARS, load$bcs_extra)
  mods <- open_dataset(load$bcs_path %||% BCS_PATH) |>
    filter(bcs_method == method) |>
    select(stratum_id, ccdate, all_of(vars)) |>
    collect() |>
    as_tibble() |>
    rename_with(\(x) paste0(x, "__", method), -c(stratum_id, ccdate))
  dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
  stopifnot(nrow(dat) == nrow(expo))

  # Single-school methods (C, D) to 0/1; shares (A) and counts stay as they are
  if (length(load$binary_methods)) {
    dat <- dat |>
      mutate(across(all_of(paste0(EM_VARS, "__", method)),
                    \(x) as.integer(x >= BINARY_CUT)))
  }

  # One sample for all conditions. Method D's missing sets are already dropped when
  # the analytic data are built (01_build_analytic_dataset.R); this also covers the
  # other methods, whose conditions can be missing in other sets
  dat <- filter(dat, if_all(all_of(paste0(c(EM_VARS, COUNT_VARS), "__", method)),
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
                by = c("leaid", "sch_yr_end")) |>
      select(-leaid)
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
  d <- s$keep(dat)
  # the model: the saved specification, or its lag window changed
  spec <- if (is.null(s$model_lags)) pm_spec else with_lags(pm_spec, s$model_lags)
  if (!is.null(s$edit_spec)) spec <- s$edit_spec(spec)
  if (!is.null(s$model_lags) || !is.null(s$edit_spec)) print_model_spec(spec, interaction = TRUE)

  main <- if (is.null(s$keep_var)) run_main_grid(d, spec)
  em <- if (is.null(s$keep_var)) {
    run_em_grid(d, spec, EM_VARS, method, count_vars = COUNT_VARS, step = step)
  } else {
    # Rows differ per building condition
    map(c(EM_VARS, COUNT_VARS), \(v) {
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

ratio_tab <- em_all |>
  tidy_ratio(VAR_LABELS, group_cols = c("scenario", "visit")) |>
  mutate(ratio_ci = fmt_rr(estimate, lo, hi), p = fmt_p(p_interaction))
write_csv(ratio_tab, file.path(OUT_DIR, "sensitivity_ratio_of_rrs.csv"))
print(ratio_tab |> select(scenario, visit, label, ratio_ci, p), n = 60)


## ===============================================
#' Plots ----
## ===============================================

# ED visits vs inpatient by shape; All visits is in the tables only.
PLOT_VISITS <- c("ED visits", "Inpatient")
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)

primary <- scenario_levels[1]
# bold the primary analysis (markdown, needs element_markdown() on the axis)
scenario_lab <- \(x) factor(if_else(x == primary, paste0("**", x, "**"), x),
                            levels = if_else(scenario_levels == primary,
                                             paste0("**", primary, "**"), scenario_levels))

## ===============================================
#' Main effect by scenario ----
## ===============================================

# ED visits vs inpatient by shape; All visits is in the tables only.
main_plot <- main_all |>
  filter(visit %in% PLOT_VISITS) |>
  mutate(scenario = scenario_lab(scenario),
         visit = factor(visit, levels = PLOT_VISITS)) |>
  ggplot(aes(rr, scenario, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6, reverse = TRUE)) +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(pm_spec$per)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom") +
  rr_log_axis()
print(main_plot)
save_plot(main_plot, "sensitivity_main_effects", OUT_DIR, width = 7.5, height = 6)

## ===============================================
#' Ratio of RRs by scenario: one figure per building condition ----
## ===============================================

# Method A's ratio is per +0.10 in a share, a different scale from the 0/1 contrast
# of the other analyses, so it is left out here and has its own figure below.
ratio_main <- ratio_tab |>
  filter(visit %in% PLOT_VISITS, !str_detect(scenario, "^Method A"))

plot_one_condition <- function(d) {
  lab <- d$label[1]
  p <- d |>
      mutate(scenario = scenario_lab(scenario),
           visit = factor(visit, levels = PLOT_VISITS)) |>
    ggplot(aes(estimate, scenario, shape = visit)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6, reverse = TRUE)) +
    scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(title = lab,
         x = expression("Ratio of PM"[2.5]~"rate ratios"),
         subtitle = if (str_detect(lab, "issues|faults")) "2+ issues vs 0" else "Condition present vs absent",
         y = NULL) +
    theme_pub() +
    theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom",
          plot.title = element_text(face = "bold")) +
    rr_log_axis()
  print(p)
  slug <- str_replace_all(str_to_lower(lab), "[^a-z0-9]+", "_") |> str_remove("_$")
  save_plot(p, paste0("sensitivity_ratio_of_rrs_", slug), OUT_DIR, width = 7.5, height = 6)
  invisible(p)
}
ratio_plots <- ratio_main |> group_split(label) |> map(plot_one_condition)

## ===============================================
#' Method A: ratio of RRs per +0.10 in the share ----
## ===============================================

# Conditions on the axis with N, ED visits vs inpatient by shape.
EM_LABELS <- c("Any water intrusion", "Mold / water damage", "Poor moisture rating",
               "Air intake hazard", "Poor ventilation rating")
fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE)
ratio_a <- ratio_tab |>
  filter(visit %in% PLOT_VISITS, str_detect(scenario, "^Method A"), label %in% EM_LABELS) |>
  mutate(visit = factor(visit, levels = PLOT_VISITS),
         label = factor(label, levels = EM_LABELS)) |>
  group_by(label) |>
  mutate(label_n = paste0("**", label, "**<br>(", paste0(visit, " N = ", fmt_n(n_cases),
                                                          collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(label_n = factor(label_n, levels = unique(label_n[order(label)])))
if (nrow(ratio_a) > 0) {
  method_a_plot <- ggplot(ratio_a, aes(estimate, label_n, shape = visit)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6, reverse = TRUE)) +
    scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(x = expression("Ratio of PM"[2.5]~"rate ratios per +0.10 in the share of assigned schools with the condition"),
         y = NULL) +
    theme_pub() +
    theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom") +
    rr_log_axis(ticks = seq(0.9, 1.1, by = 0.01), minor = 0.005)
  print(method_a_plot)
  save_plot(method_a_plot, "sensitivity_method_a_ratio_of_rrs", OUT_DIR, width = 7.5, height = 6)
}
