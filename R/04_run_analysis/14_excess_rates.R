#' Excess visits per 100,000 children per school year (September-June) for a
#' 5 ug/m3 increase in PM2.5, overall and by each combined building condition
#' (any moisture-related, any ventilation-related), with present-minus-absent
#' differences. Census child counts give the denominators.
#'
#' Excess rate = baseline rate x (RR - 1) / RR.
#'
#' Reads local files only (no drive): school conditions by block group and age
#' (data/analytic_vars/D), case counts from 02_descriptives.R, and rate ratios
#' from 04_main_effects.R and 05_effect_modification.R. Needs a Census
#' API key the first time, to download the child counts.
#' Output: results/analytic/excess_rates/ and
#' results/tables/supp_table_excess_rates.docx
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(here)
library(arrow)
library(flextable)

source(here("R", "00_helper_functions", "building_conditions.R"))
source(here("R", "00_helper_functions", "number_format.R"))
source(here("R", "00_helper_functions", "docx_metadata.R"))

OUT_DIR <- here("results", "analytic", "excess_rates")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
POP_CACHE <- here("data", "geography", "census_bg_child_pop.rds")

METHOD <- "D"
YEARS <- 2005:2019
AGES <- 5:17
NYC_COUNTIES <- c("36005", "36047", "36061", "36081", "36085")
# ACS 5-year estimates on 2010 block groups, labelled by their end year. Years
# between 2010 and 2013 are interpolated; years before 2010 are held at 2010
# (the 2000 Census uses different block groups).
ACS_YEARS <- 2013:2019
N_SIM <- 10000L
set.seed(20261223)

## ===============================================
#' Child population by block group, age and year ----
## ===============================================

# get_census_2010() ----
# Single years of age (table P014, population under 20). Male age a is variable
# number 3 + a, female 24 + a.
get_census_2010 <- function() {
  vars <- tibble(age = rep(AGES, 2),
                 variable = sprintf("P014%03d", c(3 + AGES, 24 + AGES)))
  tidycensus::get_decennial(geography = "block group", variables = vars$variable,
                            state = "NY", year = 2010, sumfile = "sf1") |>
    left_join(vars, by = "variable") |>
    summarise(pop = sum(value), .by = c(GEOID, age)) |>
    mutate(year = 2010L)
}

# get_acs_year() ----
# ACS table B01001 has age groups 5-9, 10-14 and 15-17 (male 4-6, female
# 28-30); each group is split evenly over its single years.
get_acs_year <- function(yr) {
  groups <- list(5:9, 10:14, 15:17)
  vars <- tibble(variable = sprintf("B01001_%03d", c(4:6, 28:30)),
                 group = rep(1:3, 2))
  tidycensus::get_acs(geography = "block group", variables = vars$variable,
                      state = "NY", year = yr, survey = "acs5") |>
    left_join(vars, by = "variable") |>
    summarise(pop = sum(estimate), .by = c(GEOID, group)) |>
    mutate(age = map(group, \(g) groups[[g]]), pop = pop / lengths(age),
           year = as.integer(yr)) |>
    unnest(age) |>
    select(GEOID, age, pop, year)
}

if (!file.exists(POP_CACHE)) {
  pop_src <- bind_rows(get_census_2010(), map(ACS_YEARS, get_acs_year))
  saveRDS(pop_src, POP_CACHE)
}

# One row per block group x age x study year (non-NYC)
pop <- readRDS(POP_CACHE) |>
  filter(!substr(GEOID, 1, 5) %in% NYC_COUNTIES) |>
  filter(!is.na(pop)) |>
  # a block group listed in only one source year keeps that value for all years
  summarise(pop = list(if (n() == 1) rep(pop, length(YEARS))
                       else approx(year, pop, xout = YEARS, rule = 2)$y),
            .by = c(GEOID, age)) |>
  mutate(year = list(YEARS)) |>
  unnest(c(year, pop))

## ===============================================
#' Child-years with and without each condition ----
## ===============================================

# Same flags and exclusions as the case rows: a block group x age x school year
# with any required condition missing is left out, as those cases were.
flags <- open_dataset(here("data", "analytic_vars", METHOD)) |>
  select(bg_id, age, sch_yr_end, all_of(BC_RAW)) |>
  collect() |>
  as_tibble() |>
  mutate(age = as.integer(age), sch_yr_end = as.integer(sch_yr_end)) |>
  filter(if_all(all_of(BC_RAW), \(x) !is.na(x))) |>
  add_condition_flags(method = NULL) |>
  select(bg_id, age, sch_yr_end, all_of(BC_STRATA))

# A September-June season in calendar year Y is January-June of school year Y
# (6 months) and September-December of school year Y + 1 (4 months).
child_years <- bind_rows(
  mutate(pop, sch_yr_end = year, w = 0.6),
  mutate(pop, sch_yr_end = year + 1L, w = 0.4)
) |>
  left_join(flags, by = c("GEOID" = "bg_id", "age", "sch_yr_end")) |>
  mutate(child_years = pop * w)

coverage <- sum(child_years$child_years[!is.na(child_years$moisture_any)]) /
  sum(child_years$child_years)
message("Share of non-NYC child-years with a school and its conditions: ",
        round(100 * coverage, 1), "%")
stopifnot("too few children matched: check block group vintage" = coverage > 0.95)

matched <- filter(child_years, !is.na(moisture_any), !is.na(ventilation_any))
denom <- bind_rows(
  tibble(variable = "overall", level = "All cases",
         child_years = sum(matched$child_years)),
  map(BC_STRATA, \(v) {
    matched |>
      summarise(child_years = sum(child_years), .by = all_of(v)) |>
      transmute(variable = v,
                level = if_else(.data[[v]] == 1, "Present", "Absent"),
                child_years)
  })
)

## ===============================================
#' Case counts and rate ratios ----
## ===============================================

VISITS <- c("All visits", "ED visits", "Inpatient")
labels <- c(overall = "Overall", BC_LABELS[BC_STRATA])

# Cases with each condition present (02_descriptives.R); the rest of that visit
# type's cases are the ones without it (no case is missing a condition)
present <- read_csv(here("results", "analytic", "descriptives",
                         "conditions_prevalence_cases.csv"),
                    col_types = cols(level = col_character())) |>
  filter(variable %in% BC_STRATA, level == "Present", visit %in% VISITS)
cases <- bind_rows(
  distinct(present, visit, n_cases) |>
    transmute(visit, variable = "overall", level = "All cases", n_cases),
  transmute(present, visit, variable, level, n_cases = n),
  transmute(present, visit, variable, level = "Absent", n_cases = n_cases - n)
)

em_file <- \(f) read_csv(here("results", "analytic", "effect_modification", f),
                         show_col_types = FALSE) |>
  filter(variable %in% BC_STRATA, visit %in% VISITS)
rr_level <- em_file("pm25_em_rate_ratios.csv")
rr_ratio <- em_file("pm25_em_ratio_of_rrs.csv")
rr_all <- read_csv(here("results", "analytic", "main_effects", "pm25_main_effects.csv"),
                   show_col_types = FALSE) |>
  filter(age_band == "All ages", dx_group == "All respiratory")
# The counts and rate ratios must come from the same rows
stopifnot(nrow(rr_all) == 3,
          all(rr_all$n_cases == cases$n_cases[cases$variable == "overall"][
            match(rr_all$visit, cases$visit[cases$variable == "overall"])]))

# Standard error of a log rate ratio from its 95% interval
log_se <- \(lo, hi) (log(hi) - log(lo)) / (2 * qnorm(0.975))

# draw_log_rr() ----
# Simulated log rate ratios for one visit type and condition. The two levels come
# from one model, so they are correlated; their covariance follows from the
# variances of the two levels and of their ratio:
# cov(absent, present) = (var_absent + var_present - var_ratio) / 2
draw_log_rr <- function(vis, var) {
  if (var == "overall") {
    r <- filter(rr_all, visit == vis)
    return(list("All cases" = rnorm(N_SIM, log(r$rr), log_se(r$lo, r$hi)),
                est = c("All cases" = log(r$rr))))
  }
  l <- filter(rr_level, visit == vis, variable == var) |>
    arrange(level)   # Absent, Present
  q <- filter(rr_ratio, visit == vis, variable == var)
  stopifnot(identical(l$level, c("Absent", "Present")), nrow(q) == 1)
  v <- log_se(l$lo, l$hi)^2
  cv <- (sum(v) - log_se(q$lo, q$hi)^2) / 2
  sims <- MASS::mvrnorm(N_SIM, log(l$estimate), matrix(c(v[1], cv, cv, v[2]), 2))
  list(Absent = sims[, 1], Present = sims[, 2],
       est = c(Absent = log(l$estimate[1]), Present = log(l$estimate[2])))
}

## ===============================================
#' Excess rates ----
## ===============================================

# Baseline rates are treated as fixed, so the intervals carry the uncertainty of
# the rate ratios only.
ci <- \(x) quantile(x, c(0.025, 0.975), names = FALSE)

one_result <- function(vis, var) {
  cnt <- filter(cases, visit == vis, variable == var) |>
    left_join(denom, by = c("variable", "level")) |>
    arrange(level)
  rate <- set_names(1e5 * cnt$n_cases / cnt$child_years, cnt$level)
  d <- draw_log_rr(vis, var)
  excess <- map(set_names(cnt$level), \(l) rate[[l]] * (1 - exp(-d[[l]])))

  out <- tibble(
    visit = vis, variable = var, level = cnt$level,
    n_cases = cnt$n_cases, child_years = cnt$child_years,
    rate_per_100k = unname(rate[cnt$level]),
    excess_per_100k = unname(rate[cnt$level] * (1 - exp(-d$est[cnt$level]))),
    excess_lo = map_dbl(excess, \(x) ci(x)[1]),
    excess_hi = map_dbl(excess, \(x) ci(x)[2])
  )
  if (var == "overall") return(out)

  diff <- excess$Present - excess$Absent
  add_row(out, visit = vis, variable = var, level = "Difference (present - absent)",
          rate_per_100k = rate[["Present"]] - rate[["Absent"]],
          excess_per_100k = out$excess_per_100k[out$level == "Present"] -
            out$excess_per_100k[out$level == "Absent"],
          excess_lo = ci(diff)[1], excess_hi = ci(diff)[2])
}

res <- expand_grid(vis = VISITS, var = c("overall", BC_STRATA)) |>
  pmap(one_result) |>
  list_rbind() |>
  mutate(condition = unname(labels[variable]), .after = visit)
write_csv(res, file.path(OUT_DIR, "excess_rates.csv"))
print(res, n = Inf, width = Inf)

## ===============================================
#' Supplemental Word table ----
## ===============================================

num <- \(x) if_else(is.na(x), "", fmt_sig(x))
tab <- res |>
  filter(visit != "All visits") |>
  transmute(
    visit = recode(visit, Inpatient = "Hospitalizations"),
    group = case_when(variable == "overall" ~ "All children",
                      level == "Present" ~ paste0(condition, ": present"),
                      level == "Absent" ~ paste0(condition, ": absent"),
                      .default = "   Difference (present minus absent)"),
    visits = if_else(is.na(n_cases), "", format(n_cases, big.mark = ",", trim = TRUE)),
    cy = if_else(is.na(child_years), "",
                 format(round(child_years), big.mark = ",", trim = TRUE)),
    rate = num(rate_per_100k),
    excess = paste0(num(excess_per_100k), " (", num(excess_lo), ", ", num(excess_hi), ")")
  )

# No cell padding
no_pad <- \(ft, part) padding(ft, padding.top = 0, padding.bottom = 0,
                              padding.left = 0, padding.right = 0, part = part)

ft <- as_grouped_data(tab, groups = "visit") |>
  as_flextable(hide_grouplabel = TRUE) |>
  set_header_labels(group = "Group", visits = "Visits", cy = "Child-years",
                    rate = "Visits per 100,000",
                    excess = "Excess visits per 100,000 (95% CI)") |>
  theme_booktabs() |>
  align(j = -1, align = "center", part = "all") |>
  align(j = 1, align = "left", part = "all") |>
  bold(part = "header") |>
  font(fontname = "Arial", part = "all") |>
  fontsize(size = 9, part = "all") |>
  width(j = 1, width = 2.5) |>
  width(j = 2:4, width = 0.8) |>
  width(j = 5, width = 1.6) |>
  add_footer_lines(paste0(
    "Excess visits for a 5 µg/m³ increase in PM2.5 (cumulative over lags 0–6): baseline ",
    "rate × (rate ratio − 1) / rate ratio. Rates are per 100,000 children aged 5–17 per ",
    "school year (September–June), 2005–2019, outside New York City. Children were ",
    "counted by census block group (2010 Census; American Community Survey 5-year ",
    "estimates, 2013–2019; 2005–2009 use 2010 counts) and assigned schools as cases were. Intervals reflect ",
    "uncertainty in the rate ratios only. Baseline rates are unadjusted, so differences ",
    "between groups also reflect differences in the populations and in health care use. ",
    BC_NOTE))
ft <- ft |> no_pad("all") |> no_pad("footer")

docx <- here("results", "tables", "supp_table_excess_rates.docx")
save_as_docx(ft, path = docx, pr_section = officer::prop_section(
  page_size = officer::page_size(width = 8.5, height = 11),
  page_margins = officer::page_mar(left = 0.75, right = 0.75, top = 0.75, bottom = 0.75)))
scrub_docx_metadata(docx)
