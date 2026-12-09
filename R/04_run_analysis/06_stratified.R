#' Stratified analyses: PM2.5 main effect and effect modification by building
#' conditions within strata of (1) diagnosis group, (2) age / school level,
#' (3) the assigned school's locale and free/reduced lunch share (stand-ins for
#' district sociodemographics) and (4) district open enrollment. Method D,
#' school-year months, temperature-adjusted; every stratum is fitted for all
#' visits, ED visits and inpatient.
#' Run after 04_main_effects.R; needs the encrypted drive mounted.
#' Output: results/analytic/stratified/ (CSVs and forest plots)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dlnm)
library(tidyverse)
library(here)
library(survival)
library(arrow)
library(ggtext)   # element_markdown(): bold stratum names in axis labels

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "model_building.R"))
source(here("R", "00_helper_functions", "effect_modification.R"))
source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "analysis_run.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
SPEC_DIR <- here("results", "analytic", "model_building")
OUT_DIR <- here("results", "analytic", "stratified")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pm_spec <- load_model_spec("pm25", SPEC_DIR)   # temperature-adjusted
print_model_spec(pm_spec, interaction = TRUE)   # prints the model this script runs

# Same building conditions and method as the primary analysis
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
METHOD <- "D"

# Ordinal counts in every stratum would double the number of models; they are
# left to the primary analysis. Set to COUNT_VARS to include them.
COUNT_VARS_STRATA <- NULL

# Diagnosis groups: clinically distinct mechanisms. Influenza is its own group
# (epidemic, seasonal); URI is kept apart from lower respiratory infection
# (more than half of cases). Same grouping as the exploratory report.
DX_GROUPS <- list(
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Other (symptoms, failure)"   = c("resp_symptoms", "resp_failure")
)

# Age bands follow school level: grade = age - 5, and grade_level() in
# weights.R puts grades 0-5 in elementary, 6-8 middle, 9-12 high
AGE_BANDS <- list("Elementary (5-10)" = 5:10, "Middle (11-13)" = 11:13,
                  "High (14-17)" = 14:17)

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
  select(stratum_id, ccdate, all_of(c(EM_VARS, COUNT_VARS))) |>
  collect() |>
  as_tibble() |>
  rename_with(\(x) paste0(x, "__", METHOD), -c(stratum_id, ccdate))

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))   # the join must not add or drop rows

## Binary conditions ----
# Method D gives each cell one school, so its flags are 0/1, except for the ~1%
# of cells whose school has several buildings (then a floor-area share): those
# are "poor" when at least BINARY_CUT of the school's area is poor. The ordinal
# counts are left as they are. Missing stays missing.
BINARY_CUT <- 0.5
dat <- dat |>
  mutate(across(all_of(paste0(EM_VARS, "__", METHOD)),
                \(x) as.integer(x >= BINARY_CUT)))

## One sample for all conditions ----
# Matched sets whose school has no value for a building condition are dropped when
# the analytic data are built (01_build_analytic_dataset.R), as in 05.
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(dat[paste0(c(EM_VARS, COUNT_VARS), "__", METHOD)]))

## School crosswalk: district confidence, open enrollment, school traits ----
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
  # open enrollment of the serving district; locale and free/reduced lunch share
  # of the assigned school (stand-ins for district sociodemographics)
  left_join(select(readRDS(here("data", "ccd", "district_open_enrollment.rds")),
                   leaid, sch_yr_end, open_enrollment),
            by = c("leaid", "sch_yr_end")) |>
  left_join(select(readRDS(here("data", "ccd", "ccd_school_covariates.rds")),
                   ncessch, sch_yr_end, locale_group, pct_frl),
            by = c("ncessch", "sch_yr_end")) |>
  select(-leaid, -ncessch)

n_before <- nrow(dat)
dat <- left_join(dat, cells, by = c("bg_id", "age", "sch_yr_end"))
stopifnot(nrow(dat) == n_before)   # one crosswalk row per cell

# Free/reduced lunch in thirds of the cases' schools (cut points from the case
# rows, so each third holds about the same number of cases)
frl_cuts <- quantile(dat$pct_frl[dat$case == 1], c(1 / 3, 2 / 3), na.rm = TRUE)
dat <- dat |>
  mutate(frl_third = cut(pct_frl, c(-Inf, frl_cuts, Inf),
                         labels = c("Low FRL", "Middle FRL", "High FRL")))
print(frl_cuts)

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
  make_strata("School FRL share", set_names(levels(dat$frl_third)) |> as.list(),
              \(d, x) filter(d, frl_third == x)),
  make_strata("Open enrollment", list("School choice" = "Y", "No school choice" = "N"),
              \(d, x) filter(d, open_enrollment == x))
)

## ===============================================
#' Fit ----
## ===============================================

# Each fit refits the temperature adjustment, so this takes a long while:
# strata x visit types x building conditions.
fits <- run_em_strata(dat, pm_spec, strata, EM_VARS, METHOD,
                      count_vars = COUNT_VARS_STRATA)

## ===============================================
#' Exports ----
## ===============================================

# Tables ----
write_csv(fits$main, file.path(OUT_DIR, "stratified_main_effects.csv"))
write_csv(fits$em, file.path(OUT_DIR, "stratified_em_all_terms.csv"))

ratio_tab <- fits$em |>
  tidy_ratio(VAR_LABELS, group_cols = c("family", "level", "visit")) |>
  # p is the test of the cumulative ratio of rate ratios (1 df per indicator, so
  # it agrees with the ratio's interval); p_joint is the secondary joint test of
  # all interaction coefficients, which also reacts to lag-shape differences.
  # False discovery rate (Benjamini-Hochberg) over all stratified interaction
  # tests within a visit type: these are exploratory, so the aim is to limit the
  # share of false leads among the flagged results, not to prove any one. The
  # raw p stays alongside.
  group_by(visit) |>
  mutate(p_fdr_value = p.adjust(p_interaction, method = "BH")) |>
  ungroup() |>
  mutate(ratio_ci = fmt_rr(estimate, lo, hi), p = fmt_p(p_interaction),
         p_fdr = fmt_p(p_fdr_value)) |>
  select(-p_fdr_value)
write_csv(ratio_tab, file.path(OUT_DIR, "stratified_ratio_of_rrs.csv"))
print(ratio_tab |> select(family, level, visit, label, ratio_ci, p, p_fdr, p_joint), n = 60)

# Forest plots ----
# Visit type is marked by shape, the same in every plot and script: circle = all
# visits, square = ED visits, diamond = inpatient.
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)

# Main effect by stratum ----
level_order <- map_chr(strata, "level") |> unique()
fam_of <- \(x) factor(x, levels = unique(map_chr(strata, "family")))

# Facet titles go above their panels (facet_wrap), and panel heights follow the
# number of strata in each family, so rows are evenly spaced across panels
# (ggh4x::force_panelsizes). The log RR axis and faint gridlines are from
# rr_log_axis() (visualization.R), as in the main effects plots.
fam_all <- map_chr(strata, "family")
fam_sizes <- map_int(unique(fam_all), \(f) sum(fam_all == f))   # strata per family
panel_rows <- ggh4x::force_panelsizes(rows = unit(fam_sizes, "null"))

# Axis label: stratum in bold, then each visit type's number of cases on its own
# line. (Diagnosis and all-visits strata are left out here: diagnosis is in
# 04_main_effects.R.) Needs element_markdown() on the axis.
fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE)
main_d <- fits$main |>
  filter(visit != "All visits", family != "Diagnosis") |>
  mutate(level = factor(level, levels = level_order), family = fam_of(family),
         visit = factor(visit, levels = names(VISIT_TYPES))) |>
  group_by(family, level) |>
  mutate(level_lab = paste0("**", level, "**<br>(",
                            paste0(visit, " N = ", fmt_n(n_cases), collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(level_lab = factor(level_lab, levels = unique(level_lab[order(level)])),
         family = droplevels(family))
# panel heights follow the strata per family in the plotted data
panel_rows_main <- ggh4x::force_panelsizes(
  rows = unit(as.numeric(table(distinct(main_d, family, level)$family)), "null"))

main_plot <- main_d |>
  ggplot(aes(rr, level_lab, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  # reverse = TRUE: points stack in the same order as the N lines in the label
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6, reverse = TRUE)) +
  facet_wrap(vars(family), ncol = 1, scales = "free_y") +
  panel_rows_main +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(pm_spec$per)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom") +
  rr_log_axis()
print(main_plot)
save_plot(main_plot, "stratified_main_effects", OUT_DIR, width = 7.5, height = 11)

# Ratio of RRs: one figure per stratification factor x visit type ----
# Colours mark the building condition. They are colour-blind friendly (Okabe-Ito)
# and avoid the blue and vermillion that mean absent / present in the main
# effect modification plots. The shape is the figure's visit type.
COND_COLORS <- set_names(c("#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#000000"),
                         unname(VAR_LABELS[EM_VARS]))

walk(unique(map_chr(strata, "family")), \(fam) {
  walk(names(VISIT_TYPES), \(v) {
    d <- ratio_tab |>
      filter(family == fam, visit == v) |>
      group_by(level) |>
      # N: the stratum's cases (the largest across conditions, since a few
      # conditions are missing for some cases)
      mutate(level_lab = paste0("**", level, "**<br>(N = ", fmt_n(max(n_cases)), ")")) |>
      ungroup() |>
      mutate(level_lab = factor(level_lab, levels = unique(level_lab[order(factor(level, level_order))])),
             label = factor(label, levels = unname(VAR_LABELS)))
    p <- ggplot(d, aes(estimate, level_lab, colour = label)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
      geom_pointrange(aes(xmin = lo, xmax = hi), shape = VISIT_SHAPES[[v]],
                      position = position_dodge(width = 0.7, reverse = TRUE)) +
      scale_colour_manual(values = COND_COLORS, name = NULL) +
      scale_y_discrete(limits = rev) +
      labs(x = expression("Ratio of PM"[2.5]~"rate ratios (condition present vs absent)"),
           y = NULL, title = fam, subtitle = v) +
      theme_pub() +
      theme(legend.position = "bottom", axis.text.y = element_markdown(colour = "black")) +
      guides(colour = guide_legend(nrow = 2)) +
      rr_log_axis()
    print(p)
    # taller with more strata, since five conditions are dodged within each
    save_plot(p, paste0("stratified_ratio_", str_replace_all(tolower(fam), "[^a-z]+", "_"),
                        "_", str_replace_all(tolower(v), "[^a-z]+", "_")),
              OUT_DIR, width = 7, height = 2 + 1.1 * n_distinct(d$level))
  })
})
