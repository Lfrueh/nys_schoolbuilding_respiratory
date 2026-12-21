#' Attributable burden: the number and share of respiratory ED visits and
#' hospitalizations attributable to PM2.5 above a daily threshold, overall and
#' within levels of each combined building condition (any moisture-related vs
#' none, any ventilation-related vs none). Primary threshold: the WHO 2021
#' 24-hour guideline (15 ug/m3), applied to each day of the lag window;
#' sensitivity: 6 ug/m3 (the model's reference value, near the WHO annual
#' guideline). Same model and data as the effect modification analysis (05).
#' Run after 04_main_effects.R (saved specification); needs the drive mounted.
#' Output: results/analytic/attributable/ (CSVs and a figure)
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
OUT_DIR <- here("results", "analytic", "attributable")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

pm_spec <- load_model_spec("pm25")
print_model_spec(pm_spec, interaction = TRUE)

METHOD <- "D"
EM_VARS <- BC_STRATA            # the two combined flags
VAR_LABELS <- BC_LABELS

# Thresholds (ug/m3), applied to each daily lag. The WHO value is a 24-hour
# guideline, and a weekly mean would hide single bad days, so the cap is applied
# to every lag (0-6) before the lag-response is applied. 6 = the model reference.
THRESHOLDS <- c("WHO 24-hour guideline (15)" = 15, "Reference value (6)" = 6)

# Monte Carlo draws of the coefficients for empirical CIs (Gasparrini & Leone
# 2014). The cluster-robust covariance is used, so the CIs account for county
# clustering. 1000 draws; seed fixed so the CIs reproduce.
N_SIM <- 1000L
set.seed(20241217)

## ===============================================
#' Data ----
## ===============================================

# Same rows and building flags as 05_effect_modification.R / 06_stratified.R:
# September-June months with PM2.5, method D school, flags from
# add_condition_flags().
temp_lag_cols <- unname(unlist(map(pm_spec$adjust, "lag_cols")))
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, resp_group, inpt,
         all_of(pm_spec$lag_cols), all_of(temp_lag_cols)) |>
  collect() |>
  as_tibble() |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

mods <- open_dataset(BCS_PATH) |>
  filter(bcs_method == METHOD) |>
  select(stratum_id, ccdate, all_of(BC_RAW)) |>
  collect() |>
  as_tibble() |>
  rename_with(\(x) paste0(x, "__", METHOD), -c(stratum_id, ccdate))

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))
dat <- add_condition_flags(dat, METHOD, 0.5)
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(dat[paste0(c(EM_VARS, BC_RAW), "__", METHOD)]))

## ===============================================
#' Attributable-number helpers ----
## ===============================================

# The attributable number comes from attrdl() (Gasparrini & Leone 2014), as
# packaged in the lab's SALURhelper, so it is not re-implemented here. Backward
# version: for each case, the lagged exposure history x (7 lags) gives the
# attributable fraction 1 - exp(-sum_l beta_l * (x_l - threshold)) over the lags
# above the threshold. `range = c(thr, Inf)` sets lags below the threshold to the
# threshold (no excess), so the cap is applied to each daily lag, as intended.
# CIs: attrdl(sim = TRUE) draws the coefficients from their (cluster-robust)
# multivariate normal. Install once with
#   remotes::install_github("SALURBAL-Climate/SALURhelper")
stopifnot("install SALURhelper: remotes::install_github('SALURBAL-Climate/SALURhelper')" =
            requireNamespace("SALURhelper", quietly = TRUE),
          "attributable number assumes a linear exposure-response" =
            identical(pm_spec$argvar$fun, "lin"))

# attr_level() ----
# Attributable number among the cases in `x` (matrix of their PM2.5 lags) for one
# set of cross-basis coefficients: estimate and `N_SIM` simulated values.
attr_level <- function(x, cb, coef, vcov, thr) {
  one <- \(sim) SALURhelper::attrdl(
    x, cb, cases = rep(1, nrow(x)), coef = coef, vcov = vcov, model.link = "log",
    type = "an", dir = "back", cen = thr, range = c(thr, Inf),
    sim = sim, nsim = N_SIM
  )
  list(est = one(FALSE), sims = one(TRUE))
}

# summarise_an() ----
# Number, % of the group's cases (attributable fraction) and per year, with the
# 95% percentile interval of the simulated values.
summarise_an <- function(a, n_cases, n_years) {
  q <- stats::quantile(a$sims, c(0.025, 0.975), names = FALSE)
  tibble::tibble(
    n_cases = n_cases, an = a$est, an_lo = q[1], an_hi = q[2],
    af_pct = 100 * a$est / n_cases, af_lo = 100 * q[1] / n_cases,
    af_hi = 100 * q[2] / n_cases, an_per_year = a$est / n_years
  )
}

## ===============================================
#' Fit and attribute ----
## ===============================================

# One model per visit type: PM2.5 without a modifier (overall), and the PM2.5 x
# flag interaction for each combined flag. Attribution is among case days in the
# model rows (the same complete rows the model used), with the coefficients at
# each modifier level: beta_main + level * beta_interaction (variance as in
# em_predict()).
needed <- unique(c(pm_spec$lag_cols, temp_lag_cols, pm_spec$adjust_cols, pm_spec$cluster))

run_visit <- function(visit) {
  d <- filter_visit(dat, visit)
  d <- d[stats::complete.cases(d[needed]), ]
  cases <- d[d$case == 1, ]
  n_years <- n_distinct(lubridate::year(cases$ccdate))
  message("== ", visit, ": ", nrow(cases), " cases")
  x_all <- as.matrix(cases[pm_spec$lag_cols])
  rows <- list()

  # Overall: all cases, one set of coefficients
  m0 <- fit_from_spec(d, pm_spec)
  k0 <- ncol(m0$cb)   # fit_cb() does not return k
  for (nm in names(THRESHOLDS)) {
    thr <- THRESHOLDS[[nm]]
    a <- attr_level(x_all, m0$cb, stats::coef(m0$fit)[seq_len(k0)],
                    stats::vcov(m0$fit)[seq_len(k0), seq_len(k0)], thr)
    rows[[length(rows) + 1]] <- summarise_an(a, nrow(cases), n_years) |>
      mutate(visit = visit, modifier = "Overall", level = "All cases",
             threshold = nm, prop_exposed = mean(rowSums(pmax(x_all - thr, 0)) > 0),
             .before = 1)
  }

  # Within levels of each flag. The level's coefficients are L b, with variance
  # L V L' (L = [I, level * I]).
  for (v in EM_VARS) {
    col <- paste0(v, "__", METHOD)
    m <- fit_cb_em(d, pm_spec, col)
    k <- m$k
    b <- stats::coef(m$fit)[seq_len(2 * k)]
    V <- stats::vcov(m$fit)[seq_len(2 * k), seq_len(2 * k)]
    lv <- cases[[col]]
    n <- c(`0` = sum(lv == 0), `1` = sum(lv == 1))
    for (nm in names(THRESHOLDS)) {
      thr <- THRESHOLDS[[nm]]
      a <- map(c(`0` = 0, `1` = 1), \(l) {
        L <- cbind(diag(k), l * diag(k))
        attr_level(x_all[lv == l, , drop = FALSE], m$cb,
                   as.numeric(L %*% b), L %*% V %*% t(L), thr)
      })
      for (l in c("0", "1")) {
        rows[[length(rows) + 1]] <- summarise_an(a[[l]], n[[l]], n_years) |>
          mutate(visit = visit, modifier = VAR_LABELS[[v]],
                 level = if (l == "1") "Present" else "Absent",
                 threshold = nm,
                 prop_exposed = mean(rowSums(pmax(x_all[lv == as.integer(l), , drop = FALSE] - thr, 0)) > 0),
                 .before = 1)
      }
      # Difference in the attributable share, present minus absent (percentage
      # points). The two levels' draws are independent here, although the levels
      # share coefficients (positively correlated), so this interval is a little
      # conservative (wider than the joint one).
      diff_pp <- 100 * (a[["1"]]$sims / n[["1"]] - a[["0"]]$sims / n[["0"]])
      rows[[length(rows) + 1]] <- tibble::tibble(
        visit = visit, modifier = VAR_LABELS[[v]], level = "Difference (present - absent)",
        threshold = nm, n_cases = n[["1"]] + n[["0"]],
        af_pct = 100 * (a[["1"]]$est / n[["1"]] - a[["0"]]$est / n[["0"]]),
        af_lo = quantile(diff_pp, 0.025, names = FALSE),
        af_hi = quantile(diff_pp, 0.975, names = FALSE)
      )
    }
  }
  list_rbind(rows)
}

res <- map(names(VISIT_TYPES), run_visit) |> list_rbind()

## ===============================================
#' Exports ----
## ===============================================

res <- res |>
  mutate(across(c(an, an_lo, an_hi, an_per_year), \(x) round(x, 0)),
         across(c(af_pct, af_lo, af_hi, prop_exposed), \(x) round(x, 2)),
         af_ci = sprintf("%.2f%% (%.2f, %.2f)", af_pct, af_lo, af_hi))
write_csv(res, file.path(OUT_DIR, "attributable_burden.csv"))
print(res |> select(visit, modifier, level, threshold, n_cases, an, af_ci), n = 100)

# Figure: attributable share of cases, by flag level, WHO threshold (the primary)
plot_dat <- res |>
  filter(threshold == names(THRESHOLDS)[1], level %in% c("Absent", "Present"),
         visit != "All visits") |>
  mutate(level = factor(level, c("Absent", "Present")))
p <- ggplot(plot_dat, aes(af_pct, modifier, colour = level)) +
  geom_pointrange(aes(xmin = af_lo, xmax = af_hi),
                  position = position_dodge(width = 0.5)) +
  facet_wrap(~ visit, ncol = 1) +
  scale_colour_manual(values = c(Absent = "#4D4D4D", Present = "#D55E00"),
                      name = "Building condition") +
  labs(x = "% of cases attributable to PM2.5 above 15 ug/m3 (95% CI)", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "attributable_burden.png"), p, width = 6.5, height = 4.5, dpi = 300)
