#' Word versions of the manuscript tables, made from the result CSVs (no data from
#' the encrypted drive is needed, so this can be rerun whenever the formatting
#' changes): Table 1 (cases, exposure and effect modifiers), Table 2 (building
#' conditions by school characteristics), the PM2.5 main effects, a supplemental
#' table of school / district match confidence and a supplemental table of the
#' effect modification results behind Figure 1 and the numbers behind Figure 2
#' (ratio of rate ratios by diagnosis), and the effect modification results
#' with and without adjustment for locale and district poverty.
#' Run after 02_descriptives.R, 04_main_effects.R, 05_effect_modification.R and
#' 08_effect_modification_adjusted.R.
#' Output: results/tables/*.docx
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(flextable)
library(here)

source(here("R", "00_helper_functions", "building_conditions.R"))   # condition names, order, notes
source(here("R", "00_helper_functions", "number_format.R"))
source(here("R", "00_helper_functions", "docx_metadata.R"))   # blank the user name in Word properties

DESC_DIR <- here("results", "analytic", "descriptives")
ME_DIR <- here("results", "analytic", "main_effects")
EM_DIR <- here("results", "analytic", "effect_modification")
ST_DIR <- here("results", "analytic", "stratified")
OUT_DIR <- here("results", "tables")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Same look for every table: Arial 9 pt, booktabs lines, no cell padding at all
# (flextable's default is 5 pt on every side; add any padding in Word). Indents are
# non-breaking spaces typed into the label (see indent()), so padding stays zero.
style_table <- function(ft, size = 9, header_size = size) {
  ft |>
    colformat_char(na_str = "") |>   # header and label rows have no values
    theme_booktabs() |>
    align(j = -1, align = "center", part = "all") |>
    align(j = 1, align = "left", part = "all") |>
    bold(part = "header") |>
    font(fontname = "Arial", part = "all") |>
    fontsize(size = size, part = "all") |>
    fontsize(size = header_size, part = "header") |>
    padding(padding.top = 0, padding.bottom = 0, padding.left = 0, padding.right = 0,
            part = "all")
}

# Footnote with no padding (added after style_table(), so it needs its own)
add_note <- function(ft, text) {
  ft |>
    add_footer_lines(text) |>
    padding(padding.top = 0, padding.bottom = 0, padding.left = 0, padding.right = 0,
            part = "footer")
}

indent <- \(label, depth) paste0(strrep(" ", 3 * depth), label)

# US Letter portrait (officer's default is A4). Table widths below add up to the
# text width (8.5 in less the margins); a wider table hangs over the margins.
save_word <- function(ft, name, margin = 1) {
  save_as_docx(
    ft, path = file.path(OUT_DIR, name),
    pr_section = officer::prop_section(
      page_size = officer::page_size(width = 8.5, height = 11),
      page_margins = officer::page_mar(left = margin, right = margin,
                                       top = 0.75, bottom = 0.75)))
  # officer stamps the computer's user name into the file; blank it before the table
  # is committed to a public repository
  scrub_docx_metadata(file.path(OUT_DIR, name))
}

## ===============================================
#' Table 1: cases, exposure and effect modifiers ----
## ===============================================

t1 <- read_csv(file.path(DESC_DIR, "table1_overview.csv"),
               col_types = cols(.default = "c", depth = "i", is_header = "l")) |>
  mutate(label = indent(label, depth))

# Text width 6.5 in: 3.3 + 3 x 1.05
t1_ft <- flextable(t1, col_keys = c("label", "All visits", "ED visits", "Inpatient")) |>
  set_header_labels(label = "", Inpatient = "Hospitalizations") |>
  style_table() |>
  bold(i = which(t1$is_header)) |>
  width(j = 1, width = 3.3) |>
  width(j = 2:4, width = 1.05) |>
  add_note(paste0(
    "N (%) of cases, except PM2.5 (µg/m³, median and 25th and 75th percentiles). ",
    "Subgroups are indented and need not sum to their group. Building conditions are ",
    "those of the school assigned to the case's block group (method D); percentages are ",
    "of all cases, except year built (cases whose school has a year built). ", BC_NOTE))
save_word(t1_ft, "table1_cases.docx")

## ===============================================
#' Table 2: building conditions by school characteristics ----
## ===============================================

# Conditions in table order (building_conditions.R): moisture, then ventilation
t2_cols <- c(BC_ORDER, "pct_built_before_1950", "median_year_built")
t2_labels <- c("Mold / water damage", "Poor moisture rating", "Any water intrusion",
               "2+ water issues", "1+ moisture faults",
               "Air intake hazard", "Poor vent. rating", "Any vent. issue",
               "2+ vent. issues", "1+ vent. faults",
               "Built before 1950, %", "Median year built")
t2_top <- c(rep("Moisture", 5), rep("Ventilation", 5), rep("Year built", 2))

# Case-level rows of the descriptives CSV (the same numbers as the heatmap in 02):
# an "All" row and one row per characteristic group, with a bold label row above
# each characteristic's groups
t2_data <- read_csv(file.path(DESC_DIR, "table_conditions_by_school_traits.csv"),
                    show_col_types = FALSE) |>
  filter(unit == "Cases") |>
  mutate(across(all_of(setdiff(t2_cols, "median_year_built")), fmt_sig),
         median_year_built = sprintf("%.0f", median_year_built),
         N = scales::comma(n))
t2 <- map(unique(t2_data$characteristic), \(ch) {
  rows <- filter(t2_data, characteristic == ch)
  if (ch == "All") return(mutate(rows, label = group, is_header = FALSE))
  bind_rows(tibble(label = ch, is_header = TRUE),
            mutate(rows, label = indent(group, 1), is_header = FALSE))   # groups indented
}) |>
  list_rbind() |>
  select(label, N, all_of(t2_cols), is_header) |>
  mutate(across(everything(), \(x) if_else(is.na(x), "", as.character(x))), is_header = is_header == "TRUE")

# Narrower page margins (0.6 in) give 7.3 in of text width: 1.3 + 0.45 + 12 x 0.46
t2_ft <- flextable(t2, col_keys = c("label", "N", t2_cols)) |>
  set_header_df(
    mapping = tibble(col_keys = c("label", "N", t2_cols),
                     top = c("", "", t2_top), bottom = c("", "N cases", t2_labels)),
    key = "col_keys") |>
  merge_h(part = "header") |>
  style_table(size = 8, header_size = 7.5) |>
  bold(i = which(t2$is_header)) |>
  width(j = 1, width = 1.3) |>
  width(j = 2, width = 0.45) |>
  width(j = seq_along(t2_cols) + 2, width = 0.46) |>
  add_note(paste0(
    "Percent of cases whose school has the condition; counts show 2 or more issues. ", BC_NOTE, " Characteristics are the school's, from the ",
    "CCD (locale and share of students who are non-Hispanic White, Black, or Hispanic) and the district's child poverty rate (SAIPE, ages 5-17); ",
    "poverty and the racial and ethnic shares are in thirds of cases (cut points in the labels). ",
    "Missing: the characteristic is not available for the school."))
save_word(t2_ft, "table2_conditions_by_school_traits.docx", margin = 0.6)

## ===============================================
#' Table 3: PM2.5 main effects ----
## ===============================================

# Rate ratio per 5 ug/m3 PM2.5 (cumulative over lags 0-6), ED visits and
# hospitalizations; rows are respiratory outcomes (all ages) and age groups (all
# respiratory outcomes). The all-visits estimates are in pm25_main_effects.csv.
ME_VISITS <- c("ED visits" = "ED visits", "Inpatient" = "Hospitalizations")

me <- read_csv(file.path(ME_DIR, "pm25_main_effects.csv"), show_col_types = FALSE) |>
  filter(visit %in% names(ME_VISITS))

me_row <- \(d, label, depth, is_header = FALSE) {
  d |>
    transmute(visit, n = format(n_cases, big.mark = ",", trim = TRUE), rr = rr_ci) |>
    pivot_wider(names_from = visit, values_from = c(n, rr), names_glue = "{visit}__{.value}") |>
    mutate(label = indent(label, depth), is_header = is_header)
}
header_row <- \(title) tibble(label = title, is_header = TRUE)

# Row order follows the CSV (diagnosis groups and age bands as in 04_main_effects.R)
dx_levels <- me |> filter(age_band == "All ages", dx_group != "All respiratory") |>
  pull(dx_group) |> unique()
age_levels <- me |> filter(dx_group == "All respiratory", age_band != "All ages") |>
  pull(age_band) |> unique()

t3 <- bind_rows(
  me_row(filter(me, age_band == "All ages", dx_group == "All respiratory"),
         "All cases", 0),
  header_row("Respiratory outcome"),
  map(dx_levels, \(x) me_row(filter(me, age_band == "All ages", dx_group == x), x, 1)),
  header_row("Age group"),
  map(age_levels, \(x) me_row(filter(me, dx_group == "All respiratory", age_band == x),
                              str_replace(str_remove(x, "^Ages "), "-", "–"), 1))
) |>
  mutate(is_header = coalesce(is_header, FALSE))

col_keys <- c("label", paste0(rep(names(ME_VISITS), each = 2), c("__n", "__rr")))
# Text width 6.5 in: 2.3 + 2 x (0.75 + 1.3)
t3_ft <- flextable(t3, col_keys = col_keys) |>
  set_header_df(
    mapping = tibble(col_keys = col_keys,
                     top = c("", rep(unname(ME_VISITS), each = 2)),
                     bottom = c("", rep(c("Cases, N", "RR (95% CI)"), 2))),
    key = "col_keys") |>
  merge_h(part = "header") |>
  style_table() |>
  bold(i = which(t3$is_header)) |>
  width(j = 1, width = 2.3) |>
  width(j = c(2, 4), width = 0.75) |>
  width(j = c(3, 5), width = 1.3) |>
  add_note(paste0(
    "Rate ratio (RR) per 5 µg/m³ increase in PM2.5, cumulative over lags 0–6, ",
    "from a time-stratified case-crossover design (conditional logistic regression) ",
    "adjusted for temperature, with county-clustered robust variance. September–June visits, ",
    "ages 5–17. Outcomes are fitted among all ages and age groups among all respiratory outcomes."))
save_word(t3_ft, "table3_pm25_main_effects.docx")

## ===============================================
#' Supplemental table: school and district match confidence ----
## ===============================================

# Cases in total and by urbanicity of the assigned school (columns follow the CSV;
# an "Unknown" column appears only if some assigned schools have no locale).
ms <- read_csv(file.path(DESC_DIR, "supp_match_confidence.csv"),
               col_types = cols(.default = "c"))
ms_cols <- setdiff(names(ms), "label")
# Text width 6.5 in: 2.6 + 0.9 per column, scaled if there are 6 columns
ms_w <- (6.5 - 2.6) / length(ms_cols)
ms_ft <- flextable(ms) |>
  set_header_labels(label = "") |>
  style_table(size = 8.5) |>
  width(j = 1, width = 2.6) |>
  width(j = ms_cols, width = ms_w) |>
  add_note(paste0(
    "N (%) of cases. Columns are the urbanicity (CCD locale) of the school assigned to the ",
    "case. High-confidence district: the block group lies almost entirely (>95%) in the ",
    "serving district with no fallback to a second district. Matched building: building ",
    "conditions come from matched buildings, not a campus-level link."))
save_word(ms_ft, "supp_table_match_confidence.docx")

## ===============================================
#' Supplemental table: effect modification by building conditions ----
## ===============================================

# The numbers behind Figure 1 (plus year built, which is analysed but not plotted):
# PM2.5 rate ratio at each level of each building condition, the ratio of rate
# ratios against the reference level and the interaction p-value. Rows are
# conditions with their levels indented; columns are ED visits and hospitalizations
# (All visits is in the CSVs).
EM_TAB_VISITS <- c("ED visits" = "ED visits", "Inpatient" = "Hospitalizations")
EM_TAB_VARS <- c(BC_LABELS_TABLE[BC_ORDER], year_built_cat = "Year built")
# Level order, reference level first (the ratio of RRs is against that level)
EM_TAB_LEVELS <- list(
  Absent = c("Absent", "Present"), `0` = c("0", "1", "2+"),
  `1980 or later` = c("1980 or later", "1950-1979", "Before 1950"))

fmt_est <- \(est, lo, hi) sprintf("%.2f (%.2f, %.2f)", est, lo, hi)
fmt_p <- \(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))

em_rr_tab <- read_csv(file.path(EM_DIR, "pm25_em_rate_ratios.csv"), show_col_types = FALSE) |>
  filter(visit %in% names(EM_TAB_VISITS), variable %in% names(EM_TAB_VARS)) |>
  transmute(visit, variable, level, rr = fmt_est(estimate, lo, hi))
# Interaction p-values are Benjamini-Hochberg adjusted (as in 05_effect_modification.R:
# the family is the building conditions within one visit type); the unadjusted result
# can be read from whether the ratio's CI crosses 1.
em_ratio_all <- read_csv(file.path(EM_DIR, "pm25_em_ratio_of_rrs.csv"), show_col_types = FALSE)
em_fdr <- em_ratio_all |>
  distinct(visit, variable, p_interaction) |>
  mutate(p_fdr = p.adjust(p_interaction, method = "BH"), .by = visit)
em_ratio_tab <- em_ratio_all |>
  left_join(em_fdr, by = c("visit", "variable", "p_interaction")) |>
  filter(visit %in% names(EM_TAB_VISITS), variable %in% names(EM_TAB_VARS)) |>
  transmute(visit, variable, level, ratio = fmt_est(estimate, lo, hi),
            p = fmt_p(p_fdr))

em_long <- em_rr_tab |>
  left_join(em_ratio_tab, by = c("visit", "variable", "level")) |>
  # the reference level has no ratio of RRs (it is the denominator)
  mutate(ratio = if_else(is.na(ratio), "1 (ref)", ratio))

em_tab <- imap(EM_TAB_VARS, \(lab, var) {
  lv <- EM_TAB_LEVELS[[which(map_lgl(EM_TAB_LEVELS, \(x) any(x %in% filter(em_long, variable == var)$level)))[1]]]
  levels_d <- em_long |>
    filter(variable == var) |>
    mutate(level = factor(level, levels = lv)) |>
    arrange(level) |>
    pivot_wider(names_from = visit, values_from = c(rr, ratio, p),
                names_glue = "{visit}__{.value}") |>
    mutate(label = indent(as.character(level), 1), is_header = FALSE)
  # Interaction p belongs to the condition (same for every level): shown on its header
  p_head <- levels_d |>
    summarise(across(ends_with("__p"), \(x) first(na.omit(x)))) |>
    mutate(label = lab, is_header = TRUE)
  bind_rows(p_head, select(levels_d, -level, -ends_with("__p")))
}) |>
  list_rbind()

em_cols <- c("label", paste0(rep(names(EM_TAB_VISITS), each = 3), c("__rr", "__ratio", "__p")))
# Text width 7.1 in (0.7 in margins): 1.5 + 2 x (1.2 + 1.2 + 0.5)
em_ft <- flextable(em_tab, col_keys = em_cols) |>
  set_header_df(
    mapping = tibble(col_keys = em_cols,
                     top = c("", rep(unname(EM_TAB_VISITS), each = 3)),
                     bottom = c("", rep(c("RR (95% CI)", "Ratio of RRs (95% CI)", "Adj. P"), 2))),
    key = "col_keys") |>
  merge_h(part = "header") |>
  style_table(size = 8, header_size = 8) |>
  bold(i = which(em_tab$is_header)) |>
  width(j = 1, width = 1.5) |>
  width(j = c(2, 5), width = 1.2) |>
  width(j = c(3, 6), width = 1.2) |>
  width(j = c(4, 7), width = 0.5) |>
  add_note(paste0(
    "RR: rate ratio for a 5 µg/m³ increase in PM2.5, cumulative over lags 0–6, from a ",
    "time-stratified case-crossover design adjusted for temperature, with county-clustered ",
    "robust variance. Rates are shown at each level of the building condition of the ",
    "school assigned to the case. Ratio of RRs: RR at the level divided by the RR at the ",
    "reference level (first level listed). Adj. P: p-value for effect modification by the ",
    "condition (Wald test of the ratio of RRs), adjusted for multiple comparisons across ",
    "building conditions within each visit type (Benjamini-Hochberg); whether the 95% CI of ",
    "the ratio excludes 1 indicates the unadjusted test. ", BC_NOTE,
    " September–June visits, ages 5–17."))
save_word(em_ft, "supp_table_effect_modification.docx", margin = 0.7)

## ===============================================
#' Supplemental table: effect modification adjusted for locale and poverty ----
## ===============================================

# Ratio of rate ratios for the two combined flags without and with the extra
# PM2.5 x locale and PM2.5 x district child poverty terms (08_effect_modification_adjusted.R,
# same rows in both). BH p-values are computed here from the raw p-values, within
# visit type and model across the two flags, so this table works from the CSV alone.
ADJ_MODELS <- c("Unadjusted (same rows)" = "unadj",
                "Adjusted for locale and poverty" = "adj")
adj_long <- read_csv(file.path(EM_DIR, "pm25_em_adjusted_for_context.csv"), show_col_types = FALSE) |>
  mutate(p_fdr = p.adjust(p_interaction, method = "BH"), .by = c(visit, model)) |>
  transmute(visit, variable, model = ADJ_MODELS[model],
            ratio = fmt_est(estimate, lo, hi), p = fmt_p(p_fdr))
adj_tab <- adj_long |>
  pivot_wider(names_from = c(visit, model), values_from = c(ratio, p),
              names_glue = "{visit}__{model}__{.value}") |>
  mutate(label = EM_TAB_VARS[variable], .before = 1)

adj_cols <- c("label", paste0(rep(names(EM_TAB_VISITS), each = 4), "__",
                              rep(c("unadj", "adj"), each = 2, times = 2),
                              c("__ratio", "__p")))
# Text width 7.1 in (0.7 in margins): 1.5 + 2 x (1.0 + 0.4 + 1.0 + 0.4)
adj_ft <- flextable(adj_tab, col_keys = adj_cols) |>
  set_header_df(
    mapping = tibble(
      col_keys = adj_cols,
      top = c("", rep(unname(EM_TAB_VISITS), each = 4)),
      middle = c("", rep(c("Unadjusted", "Adjusted for locale and poverty"), each = 2, times = 2)),
      bottom = c("", rep(c("Ratio of RRs (95% CI)", "Adj. P"), 4))),
    key = "col_keys") |>
  merge_h(part = "header") |>
  style_table(size = 8, header_size = 8) |>
  width(j = 1, width = 1.5) |>
  width(j = c(2, 4, 6, 8), width = 1.0) |>
  width(j = c(3, 5, 7, 9), width = 0.4) |>
  add_note(paste0(
    "Ratio of RRs: ratio of the PM2.5 rate ratio (5 µg/m³ increase, cumulative over lags ",
    "0–6) at schools with the condition to the rate ratio at schools without it, from a ",
    "time-stratified case-crossover design adjusted for temperature, with county-clustered ",
    "robust variance. Adjusted: the model also includes PM2.5 × school locale and ",
    "PM2.5 × district child poverty (thirds) terms; both columns use the same cases. ",
    "Adj. P: p-value for effect modification (Wald test), adjusted for multiple ",
    "comparisons across the conditions within each visit type and model ",
    "(Benjamini-Hochberg). ", BC_NOTE, " September–June visits, ages 5–17."))
save_word(adj_ft, "supp_table_effect_modification_adjusted.docx", margin = 0.7)

## ===============================================
#' Supplemental table: outcomes (respiratory diagnosis groups) ----
## ===============================================

# The primary diagnoses that define a respiratory visit, with the ICD-9-CM and
# ICD-10-CM codes of each (as prefixes, so 493 covers 493.xx) and the diagnosis
# group they fall into in the stratified models (DX_GROUPS in 04 and 06). Typed
# out for a readable table; the code lists are resp_icd_prefixes() in
# R/00_helper_functions/resp_icd.R, which the check below keeps in step.
source(here("R", "00_helper_functions", "resp_icd.R"))
outcome_rows <- tribble(
  ~type,                     ~key,             ~label,                                         ~icd9,                      ~icd10,                                                          ~model_group,
  "Non-infectious",          "asthma",         "Asthma",                                       "493",                      "J45",                                                           "Asthma & rhinitis",
  "Non-infectious",          NA,               "Acute exacerbation (within asthma)",           "493.x1, 493.x2 (4th digit 0, 1, 2, 9)", "J45.21, J45.22, J45.31, J45.32, J45.41, J45.42, J45.51, J45.52, J45.901, J45.902", "Asthma & rhinitis",
  "Non-infectious",          "rhinitis",       "Allergic and chronic rhinitis",                "472, 477",                 "J30, J31",                                                      "Asthma & rhinitis",
  "Infectious",              "acute_uri",      "Acute upper respiratory infection",            "460–465",                  "J00–J06",                                                       "Upper respiratory infection",
  "Infectious",              "influenza",      "Influenza",                                    "487, 488",                 "J09–J11",                                                       "Influenza",
  "Infectious",              "pneumonia",      "Pneumonia",                                    "480–486",                  "J12–J18",                                                       "Lower respiratory infection",
  "Infectious",              "acute_lri",      "Acute lower respiratory infection other than pneumonia (e.g., acute bronchitis, bronchiolitis)", "466", "J20–J22", "Lower respiratory infection",
  "Cause not specified",     "bronchitis_nos", "Bronchitis, not specified as acute or chronic", "490",                    "J40",                                                           "Lower respiratory infection",
  "Cause not specified",     "resp_symptoms",  "Respiratory symptoms (cough, wheezing, dyspnea, other abnormal breathing)", "786.0–786.2", "R05, R06", "Respiratory symptoms"
)
# every diagnosis group in the code definition must be in the table (and no more)
stopifnot(setequal(na.omit(outcome_rows$key), unique(resp_icd_prefixes()$resp_group)))

outcome_tab <- outcome_rows |>
  mutate(is_exac = is.na(key)) |>
  group_split(type = factor(type, unique(type))) |>
  map(\(g) bind_rows(
    tibble(label = as.character(g$type[1]), icd9 = NA_character_, icd10 = NA_character_,
           model_group = NA_character_, is_header = TRUE),
    g |> transmute(label = indent(label, 1 + is_exac), icd9, icd10, model_group,
                   is_header = FALSE))) |>
  list_rbind()

# Text width 7.1 in (0.7 in margins): 2.4 + 1.3 + 2.0 + 1.4
outcome_ft <- flextable(outcome_tab, col_keys = c("label", "icd9", "icd10", "model_group")) |>
  set_header_labels(label = "Diagnosis group", icd9 = "ICD-9-CM", icd10 = "ICD-10-CM",
                    model_group = "Group in diagnosis-specific models") |>
  style_table(size = 8, header_size = 8) |>
  bold(i = which(outcome_tab$is_header)) |>
  width(j = 1, width = 2.4) |>
  width(j = 2, width = 1.3) |>
  width(j = 3, width = 2.0) |>
  width(j = 4, width = 1.4) |>
  add_note(paste0(
    "Visits were included by primary diagnosis only. Codes are shown as prefixes ",
    "(for example, ICD-9-CM 493 includes 493.00–493.99). Asthma visits were classified as ",
    "acute exacerbations when coded as asthma with status asthmaticus or acute ",
    "exacerbation; they are part of the asthma group. Non-infectious / infectious / cause ",
    "not specified refers to whether the code states an infectious cause. ",
    "ICD-9-CM: International Classification of Diseases, Ninth Revision, Clinical ",
    "Modification; ICD-10-CM: Tenth Revision."))
save_word(outcome_ft, "supp_table_outcome_definitions.docx", margin = 0.7)

## ===============================================
#' Figure 2 table: ratio of rate ratios by diagnosis ----
## ===============================================

# The numbers behind the stratified forest plots (Figure 2 is by diagnosis): for each
# stratum, the ratio of PM2.5 rate ratios (condition present vs absent) for each
# building condition, with the interaction p-value. Same two combined flags as the
# figure (any moisture-related, any ventilation-related condition; no other condition
# is tested in the strata). strat_table() works for any
# stratification factor in the CSV (family = "Locale", "District child poverty", ...).
ST_CONDS <- BC_STRATA

strat_table <- function(fam, file) {
  rt <- read_csv(file.path(ST_DIR, "stratified_ratio_of_rrs.csv"), show_col_types = FALSE) |>
    filter(family == fam, visit %in% names(EM_TAB_VISITS), variable %in% ST_CONDS)
  # strata and conditions in the order they were fitted
  lv_order <- unique(rt$level)
  rows <- rt |>
    mutate(level = factor(level, levels = lv_order),
           variable = factor(variable, levels = ST_CONDS)) |>
    arrange(level, variable) |>
    transmute(level, label = indent(label, 1), visit, ratio = ratio_ci,
              p = p_fdr) |>
    pivot_wider(names_from = visit, values_from = c(ratio, p), names_glue = "{visit}__{.value}")
  # stratum header rows carry N (the stratum's cases: largest across conditions,
  # since a few conditions are missing for some cases)
  heads <- rt |>
    group_by(level, visit) |>
    summarise(n = format(max(n_cases), big.mark = ",", trim = TRUE), .groups = "drop") |>
    mutate(level = factor(level, levels = lv_order)) |>
    pivot_wider(names_from = visit, values_from = n, names_glue = "{visit}__n") |>
    mutate(label = as.character(level), is_header = TRUE)
  tab <- bind_rows(heads, mutate(rows, is_header = FALSE, level = factor(level, levels = lv_order))) |>
    arrange(level, desc(is_header)) |>
    select(-level)

  cols <- c("label", paste0(rep(names(EM_TAB_VISITS), each = 3), c("__n", "__ratio", "__p")))
  ft <- flextable(tab, col_keys = cols) |>
    set_header_df(
      mapping = tibble(col_keys = cols,
                       top = c("", rep(unname(EM_TAB_VISITS), each = 3)),
                       bottom = c("", rep(c("Cases, N", "Ratio of RRs (95% CI)", "Adj. P"), 2))),
      key = "col_keys") |>
    merge_h(part = "header") |>
    style_table(size = 8, header_size = 8) |>
    bold(i = which(tab$is_header)) |>
    width(j = 1, width = 1.7) |>
    width(j = c(2, 5), width = 0.6) |>
    width(j = c(3, 6), width = 1.2) |>
    width(j = c(4, 7), width = 0.5) |>
    add_note(paste0(
      "Ratio of rate ratios (RR): the PM2.5 RR (per 5 µg/m³, cumulative over lags 0–6) ",
      "where the building condition is present divided by the RR where it is absent, ",
      "within each stratum. A ratio above 1 means a larger PM2.5 effect where the ",
      "condition is present. Adj. P: p-value for the condition-by-PM2.5 interaction within the ",
      "stratum, adjusted for multiple comparisons (Benjamini-Hochberg) within each stratifying ",
      "variable and visit type; whether the 95% CI of the ratio excludes 1 indicates the ",
      "unadjusted test. Time-stratified ",
      "case-crossover design adjusted for temperature, county-clustered robust ",
      "variance. ", BC_NOTE, " September–June visits, ages 5–17."))
  save_word(ft, file, margin = 0.7)
}
strat_table("Diagnosis", "supp_table_figure2_ratio_by_diagnosis.docx")
