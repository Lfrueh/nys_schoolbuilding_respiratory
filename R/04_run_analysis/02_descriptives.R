#' Descriptive statistics for the analytic sample (the cases the models use:
#' non-NYC, school-year months, building condition and exposure present):
#' Table 1 (cases by diagnosis group, age and period, with PM2.5), prevalence of
#' the seven building conditions (method D) at the case and school level, how the
#' conditions relate to each other, exposure distributions, maps of the
#' conditions, and supplemental figures (diagnosis by age and over time, PM2.5 at
#' the school vs at home).
#' Run after 01_build_analytic_dataset.R; needs the encrypted drive mounted.
#' Output: results/analytic/descriptives/ (CSVs and figures, counts and summaries only)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(arrow)
library(sf)
library(flextable)   # Table 1 as a Word table
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "visualization.R"))

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
EXPOSURE_PATH <- file.path(LF_PATH, "env-exposures", "maxlag_14")
OUT_DIR <- here("results", "analytic", "descriptives")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Same definitions as 05_effect_modification.R: method D gives each cell one
# school; binary flags are "present" at >= BINARY_CUT of the school's floor area,
# counts are rounded and cut to 0, 1, 2+
METHOD <- "D"
BINARY_CUT <- 0.5
EM_VARS <- c("water_intrusion_any", "mold_water_damage", "moisture_poor",
             "intake_hazard_any", "ventilation_poor_adj")
COUNT_VARS <- c("count_water_intrusion", "count_ventilation_faults")
ALL_VARS <- c(EM_VARS, COUNT_VARS)
VAR_LABELS <- c(
  water_intrusion_any = "Any water intrusion",
  mold_water_damage = "Mold / water damage",
  moisture_poor = "Poor moisture rating",
  intake_hazard_any = "Air intake hazard",
  ventilation_poor_adj = "Poor ventilation rating",
  count_water_intrusion = "Water intrusion issues",
  count_ventilation_faults = "Ventilation faults"
)

# Diagnosis groups, age bands and visit types as in 06_stratified.R (diagnosis and
# age are constant within a matched set)
DX_GROUPS <- list(
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Other (symptoms, failure)"   = c("resp_symptoms", "resp_failure")
)
# Age bands as in 04_main_effects.R (also used in Table 1 and the PM2.5 comparison)
AGE_BANDS <- list("Ages 5-9" = 5:9, "Ages 10-13" = 10:13, "Ages 14-17" = 14:17)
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
         asthma_exacerbation, dx_cd, pm25_lag0, temp_mean_lag0) |>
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
cell_cols <- c(ALL_VARS, paste0(ALL_VARS, "_filled"), "campus_link_share")
cells <- open_dataset(here("data", "analytic_vars", METHOD)) |>
  select(bg_id, age, sch_yr_end, all_of(cell_cols)) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end))

n_before <- nrow(cases)
cases <- left_join(cases, cells, by = c("bg_id", "age", "sch_yr_end"))
stopifnot(nrow(cases) == n_before)   # one cell per block group x age x school year
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(cases[ALL_VARS]))

# Binary flags to 0/1 and counts to 0, 1, 2+ (as in the models)
code_conditions <- \(d) d |>
  mutate(across(all_of(EM_VARS), \(x) as.integer(x >= BINARY_CUT)),
         across(all_of(COUNT_VARS), \(x) pmin(as.integer(round(x)), 2L)))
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
    "Bronchitis, not specified"     = \(d) d$resp_group == "bronchitis_nos"),
  "Other (symptoms, failure)" = list(
    "Respiratory symptoms"          = \(d) d$resp_group == "resp_symptoms",
    "Respiratory failure"           = \(d) d$resp_group == "resp_failure")
)   # influenza stays one group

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

# Word version ----
# Three visit columns, each with Cases N (%) and PM2.5 mean (SD); three row groups
# (diagnoses with indented subgroups, age group, time period). PM2.5 is the block
# group mean (each block group's mean first); set PM_SUMMARY to "cases" for the
# mean over cases instead. Saved as .docx; open it and copy the table into the
# manuscript, or paste from the docx.
PM_SUMMARY <- "block group"
VISIT_COLS <- c("All visits" = "All visits", "ED visits" = "ED visits",
                "Inpatient" = "Hospitalizations")
SECTIONS <- c("Diagnosis group" = "Respiratory diagnoses", "Age group" = "Age group",
              "Period" = "Time period")

t1_body <- table1 |>
  mutate(
    cases = paste0(fmt_n(n), " (", fmt_pct(pct), ")"),
    pm = if (PM_SUMMARY == "block group") sprintf("%.1f (%.1f)", bg_pm_mean, bg_pm_sd)
         else sprintf("%.1f (%.1f)", pm_mean, pm_sd),
    # row label: no "elementary / middle / high" or list markers, just the category
    label = level |> str_remove("^ +- ") |> str_remove("^Ages ") |>
      str_replace("-", "\u2013")
  ) |>
  select(panel, label, depth, visit, cases, pm) |>
  pivot_wider(names_from = visit, values_from = c(cases, pm), names_glue = "{visit}__{.value}")

# One header row per row group, then its rows
# "All respiratory" is the total row ("All cases"), above the row groups
t1_all <- t1_body |>
  filter(label == "All respiratory") |>
  select(-panel) |>
  mutate(label = "All cases", is_header = FALSE)
t1_rows <- imap(SECTIONS, \(title, key) {
  bind_rows(
    tibble(label = title, depth = 0L, is_header = TRUE),
    t1_body |> filter(panel == key, label != "All respiratory") |> select(-panel) |>
      mutate(is_header = FALSE)
  )
}) |>
  list_rbind() |>
  (\(d) bind_rows(t1_all, d))()

col_keys <- c("label", paste0(rep(names(VISIT_COLS), each = 2), c("__cases", "__pm")))
t1_rows <- t1_rows |> select(all_of(c(col_keys, "depth", "is_header")))

t1_ft <- flextable(t1_rows, col_keys = col_keys) |>
  set_header_df(
    mapping = tibble(col_keys = col_keys,
                     top = c("", rep(unname(VISIT_COLS), each = 2)),
                     bottom = c("", rep(c("Cases, N (%)", "PM2.5, mean (SD)"), 3))),
    key = "col_keys"
  ) |>
  merge_h(part = "header") |>
  theme_booktabs() |>
  align(j = -1, align = "center", part = "all") |>
  align(j = 1, align = "left", part = "all") |>
  bold(i = which(t1_rows$is_header), bold = TRUE) |>
  bold(part = "header") |>
  font(fontname = "Arial", part = "all") |>
  fontsize(size = 9, part = "all") |>
  # flextable's default padding is 5 pt on every side, written into each paragraph
  # (not the cell margins Word's table properties control), so set it here
  padding(padding.top = 1, padding.bottom = 1, padding.left = 3, padding.right = 3,
          part = "all") |>
  autofit()
# indent subgroup rows (0, 1 or 2 levels)
for (d in 1:2) {
  t1_ft <- padding(t1_ft, i = which(t1_rows$depth == d & !t1_rows$is_header), j = 1,
                   padding.left = 3 + 10 * d)
}
t1_ft <- add_footer_lines(t1_ft, paste0(
  "PM2.5 in \u00b5g/m\u00b3 on the day of the visit; ", PM_SUMMARY, " mean (SD). "))
save_as_docx(t1_ft, path = file.path(OUT_DIR, "table1_cases.docx"))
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

# Share of case values filled from another wave ----
filled <- by_visit(cases) |>
  summarise(across(all_of(paste0(ALL_VARS, "_filled")), \(x) 100 * mean(x > 0)),
            .by = visit) |>
  pivot_longer(-visit, names_to = "variable", values_to = "pct_filled") |>
  mutate(variable = str_remove(variable, "_filled$"))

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
  select(ncessch, sch_yr_end, all_of(ALL_VARS), all_of(paste0(ALL_VARS, "_filled"))) |>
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
  arrange(variable, level)
write_csv(prev_case, file.path(OUT_DIR, "conditions_prevalence_cases.csv"))
write_csv(prev_school, file.path(OUT_DIR, "conditions_prevalence_schools.csv"))
write_csv(filled, file.path(OUT_DIR, "conditions_pct_filled.csv"))
write_csv(tab_prev, file.path(OUT_DIR, "table_conditions.csv"))
print(tab_prev, width = Inf, n = Inf)

## ===============================================
#' Building conditions: correlation ----
## ===============================================

# Spearman among the seven conditions (flags 0/1, counts 0/1/2), over cases. For two
# 0/1 flags Spearman is the phi coefficient (ranks of a binary variable are just
# two values, so it equals the Pearson correlation of the flags), so one measure
# covers flag x flag, flag x count and count x count. Several conditions measure
# similar things (e.g. any water intrusion vs mold / water damage), which matters
# when reading the seven effect modification tests as separate.
cor_labels <- if_else(ALL_VARS %in% COUNT_VARS, paste0(VAR_LABELS[ALL_VARS], " (count)"),
                      unname(VAR_LABELS[ALL_VARS]))
cond_cor <- cor(cases_c[ALL_VARS], method = "spearman", use = "pairwise.complete.obs")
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
save_plot(p_cor, "conditions_correlation", OUT_DIR, width = 7, height = 5.5)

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

# PM2.5 over time (annual mean on case days) and its distribution
p_pm_year <- expo_all |>
  filter(case == 1) |>
  summarise(pm = mean(pm25_lag0), .by = year) |>
  ggplot(aes(year, pm)) +
  geom_line() + geom_point() +
  labs(x = NULL, y = expression("Mean PM"[2.5]~"on case days ("*mu*"g/m"^3*")")) +
  theme_pub()
p_pm_dist <- ggplot(filter(expo_all, case == 1), aes(pm25_lag0)) +
  geom_histogram(bins = 60, fill = "grey60", colour = NA) +
  labs(x = expression("PM"[2.5]~"on case days ("*mu*"g/m"^3*")"), y = "Cases") +
  theme_pub()
p_expo <- patchwork::wrap_plots(p_pm_year, p_pm_dist, nrow = 1)
print(p_expo)
save_plot(p_expo, "exposure_pm25", OUT_DIR, width = 9, height = 4)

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
    age_band = cut(age, c(-Inf, 9, 13, Inf), labels = names(AGE_BANDS)),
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
