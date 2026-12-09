#' Main-effects model building for PM2.5 and temperature: choose the
#' exposure-response and lag-response shapes, save the tables and figures that
#' justify the choice, and save the final specifications for the final
#' analysis (effect modification by building quality).
#' Run after 01_build_analytic_dataset.R (analytic_aim2); needs the encrypted
#' drive mounted. Helpers: R/00_helper_functions/model_building.R and
#' visualization.R.
#' Output: results/analytic/model_building/ (CSVs, figures, and
#' pm25_final_spec.rds / temp_min_final_spec.rds)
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
source(here("R", "00_helper_functions", "visualization.R"))

# Paths ----
LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
OUT_DIR <- here("results", "analytic", "model_building")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Data ----
## Cases and controls with exposures ----
# Only the columns the models need are read (PM2.5 and minimum temperature,
# all lags)
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, bg_id, county_fips,
         resp_icd_cat, resp_group, asthma_exacerbation, inpt,
         starts_with("pm25"), starts_with("temp_min")) |>
  collect() |>
  mutate(summer_months = as.integer(lubridate::month(ccdate) %in% c(7, 8)))

## Rows for each exposure ----
# Rows without PM2.5 are dropped only for the PM2.5 models; temperature is
# available for them, so the two sets are built separately
expo_main <- expo |>
  filter(!is.na(pm25_lag0), summer_months == 0)

## ===============================================
#' PM2.5 (lags 0-6), adjusted for temperature ----
## ===============================================

# Primary analysis: PM2.5 cross-basis adjusted for a temperature cross-basis.
# Steps: (1) find the best knot placement for a piecewise linear curve,
# (2) compare that with smooth shapes and lag-responses, (3) save the figures
# that justify the choice, (4) save the final specification. All models in the
# grid use the same rows (see fit_cb_grid()).
pm_lag_cols <- paste0("pm25_lag", 0:6)

PM_XLAB <- expression(PM[2.5]~(mu*g/m^3))
PM_REF <- 6   # reference value (about the median), RRs are relative to this
PM_PER <- 5   # headline RR is per 5 ug/m3 increase

# Temperature adjustment ----
# Daily mean temperature over the same lags (0-6), natural splines with 3 df
# in both the exposure and the lag dimension, so temperature is flexible enough
# to remove most of its confounding without being the focus.
temp_adj <- list(
  temp = list(lag_cols = paste0("temp_mean_lag", 0:6),
              argvar = list(fun = "ns", df = 3),
              arglag = list(fun = "ns", df = 3))
)

## Step 1: knot placement for a piecewise linear curve ----
# The lag-response is held at linear while the knots are searched, so the search
# stays small; the lag shape is compared in step 2. Read the tables and plots
# (a dip = the data locate a knot there; a flat line = they do not) and accept
# more knots only for a clear gain in AIC (more than about 4 points). The
# knots are chosen from the data, so the AIC gain of the best placement is
# somewhat optimistic.
pm_knots1 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 1,
                          by = 1, adjust = temp_adj)
pm_knots2 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 2,
                          by = 2, min_gap = 3, adjust = temp_adj)
pm_knots3 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 3,
                          by = 2, min_gap = 3, adjust = temp_adj)

# (3 knots can't be drawn: read pm_knots3)
save_plot(plot_knot_search(pm_knots1), "PM_knot_search_1knot", OUT_DIR)
save_plot(plot_knot_search(pm_knots2), "PM_knot_search_2knots", OUT_DIR)
write_csv(pm_knots1, file.path(OUT_DIR, "PM_knot_search_1knot.csv"))
write_csv(pm_knots2, file.path(OUT_DIR, "PM_knot_search_2knots.csv"))
write_csv(pm_knots3, file.path(OUT_DIR, "PM_knot_search_3knots.csv"))


## Step 2: compare exposure-response and lag-response shapes ----
# Exposure-response: linear, natural splines (3 / 4 df), and the best piecewise
# linear fit with 1, 2 and 3 knots (top row of each search above). Lag-response:
# one common effect (const), step functions, linear, natural splines (3 / 4 df),
# and a separate, unconstrained effect for each lag ("integer"), the most
# flexible form. Prefer fewer parameters when AIC is within about 2 of the
# best; BIC penalizes extra terms more heavily.
pm_var_specs <- list(
  lin = list(fun = "lin"),
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4),
  pw1 = knot_spec(pm_knots1$knots[1]),
  pw2 = knot_spec(pm_knots2$knots[1]),
  pw3 = knot_spec(pm_knots3$knots[1])
)

pm_lag_specs <- list(
  const = list(fun = "strata", df = 1),
  strat2 = list(fun = "strata", df = 2),
  strat3 = list(fun = "strata", df = 3),
  lin = list(fun = "lin"),
  poly2 = list(fun = "poly", degree = 2),   # 2 df
  poly3 = list(fun = "poly", degree = 3),   # 3 df
  ns3 = list(fun = "ns", df = 3),           # 3 columns: 1 interior knot (lag 3)
  ns4 = list(fun = "ns", df = 4),
  integer = list(fun = "integer")           # one free coefficient per lag
)

pm_grid <- fit_cb_grid(expo_main, pm_lag_cols, pm_var_specs, pm_lag_specs,
                       adjust = temp_adj)
pm_grid

write_csv(pm_grid, file.path(OUT_DIR, "PM_model_comparison.csv"))

## Step 3: figures and tables to justify the final model ----
# Edit these after reading pm_grid. PM_PW is the piecewise ("stepwise")
# candidate to compare with the linear fit; PM_ER / PM_LAG is the final choice.
PM_PW <- "pw3"
PM_ER <- "lin"
PM_LAG <- "ns3"

# Lag-responses compared in the lag figure (names from pm_lag_specs)
PM_LAG_COMPARE <- c("const", "lin", "poly2", "poly3", "ns3", "ns4", "integer")

# The extremes of PM2.5 are rare and unstable (the maximum is 67), so the
# justification fits and the final model use the 1st to 99th percentile of
# lag 0. The AIC grid always uses all rows, so model choice never depends on
# the trim; 3d compares trimmed and untrimmed estimates.
PM_TRIM <- list(col = "pm25_lag0",
                range = round(unname(quantile(expo_main$pm25_lag0, c(0.01, 0.99))), 1))
pm_data <- trim_rows(expo_main, PM_TRIM)

# Predictions are made on a grid of 0.5 plus the reference + per, so the RR
# per 5 units is read exactly (and not, say, per 5.1)
pm_at <- sort(unique(c(seq(PM_TRIM$range[[1]], PM_TRIM$range[[2]], by = 0.5),
                       PM_REF, PM_REF + PM_PER)))
pm_predict <- \(m) predict_cb(m, cen = PM_REF, at = pm_at)

### 3a: piecewise linear vs linear exposure-response ----
# Same lag-response (PM_LAG), same rows. If the two curves are close, or the
# piecewise one bends only where there is little data, the linear model is the
# simpler summary; the piecewise fit then goes in as a sensitivity analysis.
pm_fit_er <- list(
  "Linear" = fit_cb(pm_data, pm_lag_cols, pm_var_specs[["lin"]],
                    pm_lag_specs[[PM_LAG]], adjust = temp_adj),
  "Piecewise linear" = fit_cb(pm_data, pm_lag_cols, pm_var_specs[[PM_PW]],
                              pm_lag_specs[[PM_LAG]], adjust = temp_adj)
)

p_pm_er <- plot_er(map(pm_fit_er, pm_predict), xlab = PM_XLAB,
                   vline = pm_var_specs[[PM_PW]]$knots)
save_plot(p_pm_er, "PM_er_linear_vs_piecewise", OUT_DIR)

### 3b: lag-response shapes ----
# Final exposure-response (PM_ER) with each lag-response. The cumulative curve
# says whether the overall effect depends on the lag shape; the lag curve (at
# PM_REF + PM_PER, relative to PM_REF) shows how risk is spread over the days.
# A constant lag-response forces the same effect at every lag, which is not
# expected biologically, so it is a reference for the others.
pm_fit_lag <- map(pm_lag_specs[PM_LAG_COMPARE], \(lag_spec) {
  fit_cb(pm_data, pm_lag_cols, pm_var_specs[[PM_ER]], lag_spec, adjust = temp_adj)
})
pm_pred_lag <- map(pm_fit_lag, pm_predict)

save_plot(plot_er(pm_pred_lag, xlab = PM_XLAB), "PM_er_by_lag_spec", OUT_DIR)
save_plot(plot_lag(pm_pred_lag, at = PM_REF + PM_PER,
                   at_labels = paste0(PM_REF + PM_PER, " vs ", PM_REF, " ug/m3")),
          "PM_lag_curves_by_lag_spec", OUT_DIR)

### 3c: model-based vs county-clustered standard errors ----
# Same model, same coefficients; only the CI changes. The clustered SEs allow
# errors to be correlated within a county (shared weather and virus waves), which
# the case-crossover likelihood does not.
pm_fit_se <- list(
  "Model-based SE" = fit_cb(pm_data, pm_lag_cols, pm_var_specs[[PM_ER]],
                            pm_lag_specs[[PM_LAG]], adjust = temp_adj),
  "County-clustered SE" = fit_cb(pm_data, pm_lag_cols, pm_var_specs[[PM_ER]],
                                 pm_lag_specs[[PM_LAG]], adjust = temp_adj,
                                 cluster = "county_fips")
)
save_plot(plot_er(map(pm_fit_se, pm_predict), xlab = PM_XLAB),
          "PM_er_clustered_vs_model_se", OUT_DIR)

### 3d: trimmed vs all rows ----
# Does cutting the extremes change the result? The county-clustered fit above
# is the trimmed one; refit it on every row (the predictions stay within the
# trimmed range, so the curves are compared where both have data).
pm_fit_trim <- list(
  "Trimmed (1st-99th percentile)" = pm_fit_se[["County-clustered SE"]],
  "All rows" = fit_cb(expo_main, pm_lag_cols, pm_var_specs[[PM_ER]],
                      pm_lag_specs[[PM_LAG]], adjust = temp_adj,
                      cluster = "county_fips")
)
save_plot(plot_er(map(pm_fit_trim, pm_predict), xlab = PM_XLAB),
          "PM_er_trimmed_vs_all_rows", OUT_DIR)

### RR per 5 units, all variants ----
pm_rr <- bind_rows(
  rr_compare(pm_fit_er, PM_REF, PM_PER) |> mutate(comparison = "exposure-response"),
  rr_compare(pm_fit_lag, PM_REF, PM_PER) |> mutate(comparison = "lag-response"),
  rr_compare(pm_fit_se, PM_REF, PM_PER) |> mutate(comparison = "standard error"),
  rr_compare(pm_fit_trim, PM_REF, PM_PER) |> mutate(comparison = "row trimming")
) |>
  relocate(comparison)
pm_rr

write_csv(pm_rr, file.path(OUT_DIR, "PM_rr_per5_comparison.csv"))

### 3e: lag-response shape by diagnosis group and visit type ----
# The final analysis stratifies by diagnosis, and groups can differ in timing
# (asthma is acute; infections can lag). The unconstrained ("integer") fit gives
# the messy picture first; the smooth shapes show whether a simpler one costs
# anything. AIC is only comparable between lag shapes within a group (same rows).
# The cumulative RR per PM_PER is what the final analysis reports, so if it
# barely moves between shapes, the shape choice matters little for the result.
# Linear exposure-response, same temperature adjustment and clustering as the
# final model, on every row (no trim).
dx_groups <- list(
  "All respiratory"             = NULL,
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Other (symptoms, failure)"   = c("resp_symptoms", "resp_failure")
)

# Strata fitted: the diagnosis groups, then ED visits and inpatient stays (all
# respiratory only, not within diagnosis groups). Each is a function that
# returns that stratum's rows. `inpt` is 1 for an inpatient stay, 0 for an ED
# visit.
lag_strata <- c(
  imap(dx_groups, \(grp, nm) {
    \(d) if (is.null(grp)) d else filter(d, resp_group %in% grp)
  }),
  list(
    "All respiratory: ED visits"  = \(d) filter(d, inpt == 0),
    "All respiratory: Inpatient"  = \(d) filter(d, inpt == 1)
  )
)

# The same candidates as the main grid (pm_lag_specs), minus the stepwise ones
dx_lag_specs <- pm_lag_specs[c("lin", "poly2", "poly3", "ns3", "ns4", "integer")]

# One fit per stratum x lag shape (8 x 6), each on that stratum's rows. Slow.
dx_lag_fits <- expand_grid(group = names(lag_strata), lag_shape = names(dx_lag_specs)) |>
  mutate(fit = pmap(list(group, lag_shape), \(group, lag_shape) {
    message("  ", group, " / ", lag_shape)
    d <- lag_strata[[group]](expo_main)
    fit_cb(d, pm_lag_cols,
           argvar = list(fun = "lin"),   # linear exposure-response
           arglag = dx_lag_specs[[lag_shape]],
           adjust = temp_adj, cluster = "county_fips")
  }))

## Fit and cumulative RR per PM_PER ----
dx_lag_rr <- dx_lag_fits |>
  mutate(rr = map(fit, \(m) rr_per(m, PM_REF, PM_PER)),
         AIC = map_dbl(fit, \(m) AIC(m$fit)),
         n_cases = map_dbl(fit, \(m) m$fit$nevent)) |>
  select(-fit) |>
  unnest(rr) |>
  group_by(group) |>
  mutate(delta_AIC = AIC - min(AIC)) |>   # 0 = best shape within the group
  ungroup() |>
  select(group, lag_shape, n_cases, rr, lo, hi, AIC, delta_AIC)
print(dx_lag_rr, n = Inf)
write_csv(dx_lag_rr, file.path(OUT_DIR, "PM_lag_shape_by_dx.csv"))

## Figures ----
# Unconstrained lag curves, one panel per stratum (the messy picture)
dx_lag_curves <- dx_lag_fits |>
  filter(lag_shape == "integer") |>
  mutate(curve = map(fit, \(m) {
    cb_lag_df(predict_cb(m, cen = PM_REF, at = PM_REF + PM_PER), PM_REF + PM_PER)
  }),
  n_cases = map_dbl(fit, \(m) m$fit$nevent)) |>
  select(group, n_cases, curve) |>
  unnest(curve)

p_dx_lag <- dx_lag_curves |>
  mutate(label = fct_inorder(paste0(group, " (n = ", format(n_cases, big.mark = ","), ")"))) |>
  ggplot(aes(lag, rr)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2) +
  geom_line() + geom_point() +
  facet_wrap(~ label, scales = "free_y") +
  scale_x_continuous(breaks = 0:6) +
  labs(x = "Lag (days)",
       y = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5])) +
  theme_pub()
save_plot(p_dx_lag, "PM_lag_unconstrained_by_dx", OUT_DIR, width = 9, height = 6)

# Cumulative RR by lag shape within each stratum: do the shapes agree?
p_dx_cum <- dx_lag_rr |>
  mutate(group = factor(group, levels = names(lag_strata)),
         lag_shape = factor(lag_shape, levels = names(dx_lag_specs))) |>
  ggplot(aes(rr, group, colour = lag_shape)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.7)) +
  scale_colour_manual(values = pub_colors(length(dx_lag_specs))) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Cumulative rate ratio per"~.(PM_PER)~mu*g/m^3~PM[2.5]), y = NULL) +
  theme_pub()
save_plot(p_dx_cum, "PM_cumulative_rr_by_dx_lag_shape", OUT_DIR, width = 7, height = 5)

## Step 4: PM final model ----
# Everything the final analysis needs to refit this model: shapes, adjustment,
# row trim, clustering and reference value. Refit it there with
#   spec <- load_model_spec("pm25"); fit_from_spec(expo_main, spec)

# Final model:
# Summer months excluded
# Linear exposure basis, natural spline lag basis (3 df), SEs clustered at the
# county level,
# Don't trim dataset, keep all data (makes comparison with temp easier later)
# Center is arbitrary since it's linear, get RRs per 5-unit increase. 
pm_final_spec <- make_spec(
  name = "pm25",
  lag_cols = pm_lag_cols,
  argvar = list(fun = "lin"),
  arglag = list(fun = "ns", df = 3),
  adjust = temp_adj,
  cluster = "county_fips",
  trim = NULL,
  cen = 6,
  per = 5,
  notes = paste0("Exposure-response ", "linear", ", lag-response ", "natural spline 3 df",
                 "; adjusted for mean temperature (ns 3 df x ns 3 df, lags 0-6); ",
                 "SEs clustered by county; summer months excluded")
)
save_model_spec(pm_final_spec, OUT_DIR)

# Check that the saved specification reproduces the fit
pm_final <- fit_from_spec(expo_main, load_model_spec("pm25", OUT_DIR))
pm_final_rr <- rr_per(pm_final, PM_REF, PM_PER)
pm_final_rr

write_csv(pm_final_rr, file.path(OUT_DIR, "PM_primary_final_rr.csv"))

## ===============================================
#' Temperature, daily minimum (lags 0-14) ----
## ===============================================

# The temperature-response is expected to be U-shaped (cold and heat both raise
# risk), usually well described by a natural spline with 3 df, so a linear
# exposure-response is not considered. The main analysis does not adjust for
# PM2.5; adjusting for it is a sensitivity analysis for later. The rows are
# not trimmed (splines are flexible enough not to be driven by the extremes).
temp_lag_cols <- paste0("temp_min_lag", 0:14)

TEMP_XLAB <- "Daily minimum temperature (°C)"

## Step 1: number of knots (df) ----
# A natural spline with df degrees of freedom has df - 1 interior knots, put at
# evenly spaced quantiles of temperature by default. So the number of knots is
# chosen first, by comparing 2-4 df (1-3 knots) across every lag-response, and
# their placement is searched in step 2. Lag-responses: as for PM2.5 plus
# splines with knots evenly spaced on the log scale of lag (more flexibility at
# the short lags), and a separate effect per lag ("integer"). "integer" with a
# 3 df exposure-response gives 45 terms, so it is slow.
temp_df_specs <- list(
  ns2 = list(fun = "ns", df = 2),
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4),
  ns5 = list(fun = "ns", df = 5)
)
temp_lag_specs <- list(
  const = list(fun = "strata", df = 1),
  lin = list(fun = "lin"),
  ns2 = list(fun = "ns", df = 2),
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4),
  log3 = list(fun = "ns", knots = dlnm::logknots(14, 3)),
  log4 = list(fun = "ns", knots = dlnm::logknots(14, 4)),
  integer = list(fun = "integer")
)

temp_grid_df <- fit_cb_grid(expo_temp, temp_lag_cols, temp_df_specs, temp_lag_specs)
temp_grid_df

write_csv(temp_grid_df, file.path(OUT_DIR, "temp_df_comparison.csv"))

## Step 2: knot placement ----
# Edit after reading temp_grid_df: the df to keep (so TEMP_DF - 1 knots) and the
# lag-response held fixed during the search.

# Using 4df and ns2 for lag, based on minimizing dBIC.
TEMP_DF <- 4
TEMP_LAG_SEARCH <- "ns2"

# Every placement of the TEMP_DF - 1 knots on a grid between the 5th and 95th
# percentile of temperature, at least 5 degrees apart and with at least 5% of
# the rows between neighboring knots, fit as a natural spline with those knots.
# Read the table and plot (a dip = the data locate a knot there; a flat line =
# they do not). The knots are chosen from the data, so the AIC gain over the
# default quantile knots is optimistic. Each candidate is one fit on all rows:
# raise `by` if it is too slow (1 degree for one knot, 2 otherwise).
temp_knots <- search_knots(
  expo_temp, temp_lag_cols, temp_lag_specs[[TEMP_LAG_SEARCH]],
  n_knots = TEMP_DF - 1, by = if (TEMP_DF - 1 == 1) 1 else 2, min_gap = 5,
  type = "ns"
)
temp_knots

# (3 knots can't be drawn: read the table)
if (TEMP_DF - 1 <= 2) {
  save_plot(plot_knot_search(temp_knots), "temp_knot_search", OUT_DIR)
}

write_csv(temp_knots, file.path(OUT_DIR, "temp_knot_search.csv"))

## Step 3: compare placement and lag-response shapes ----
# The best placement (ns_knots) against the default quantile knots at the same
# df, across every lag-response. Prefer the default if AIC is within about 2.
temp_var_specs <- c(
  temp_df_specs,
  list(ns_knots = knot_spec(temp_knots$knots[1], type = "ns"))
)

temp_grid <- fit_cb_grid(expo_temp, temp_lag_cols,
                         temp_var_specs[c(paste0("ns", TEMP_DF), "ns_knots")],
                         temp_lag_specs)
temp_grid

write_csv(temp_grid, file.path(OUT_DIR, "temp_model_comparison.csv"))

## Step 4: reference temperature and figures ----
# Edit these after reading temp_grid: "ns_knots" (searched placement) or
# "ns2" / "ns3" / "ns4" (default quantile knots).
TEMP_ER <- "ns_knots"
TEMP_LAG <- "ns4"

# Lag-responses compared in the lag figure (names from temp_lag_specs)
TEMP_LAG_COMPARE <- c("lin", "ns3", "ns4", "integer")

# Predictions stay within the 1st to 99th percentile (the tails are thin); the
# rows themselves are not trimmed because the cold and hot ends are the point
temp_range <- unname(quantile(expo_temp$temp_min_lag0, c(0.01, 0.99), na.rm = TRUE))

### Reference: minimum-risk temperature ----
# A U-shaped curve has no natural reference, so the rate ratios are measured
# against the temperature where cumulative risk is lowest within the
# prediction range.
temp_fit <- fit_cb(expo_temp, temp_lag_cols, temp_var_specs[[TEMP_ER]],
                   temp_lag_specs[[TEMP_LAG]])
TEMP_MMT <- min_risk_value(temp_fit, temp_range)
TEMP_MMT

# Cold and hot points for the lag curves and the headline RRs: 5th and 95th
# percentile of lag 0 temperature
temp_pts <- round(unname(quantile(expo_temp$temp_min_lag0, c(0.05, 0.95),
                                  na.rm = TRUE)), 1)

temp_at <- sort(unique(c(seq(temp_range[[1]], temp_range[[2]], by = 0.5),
                         TEMP_MMT, temp_pts)))
temp_predict <- \(m) predict_cb(m, cen = TEMP_MMT, at = temp_at)

### Exposure-response: df and knot placement ----
# Same lag-response, all curves relative to the same reference. The dotted
# lines mark the reference and the chosen shape's knots (the default quantile
# knots are not stored in the spec, so none are drawn for ns2 / ns3 / ns4).
temp_fit_er <- map(temp_var_specs, \(var_spec) {
  fit_cb(expo_temp, temp_lag_cols, var_spec, temp_lag_specs[[TEMP_LAG]])
})

save_plot(plot_er(map(temp_fit_er, temp_predict), xlab = TEMP_XLAB,
                  vline = c(TEMP_MMT, temp_var_specs[[TEMP_ER]]$knots)),
          "temp_er_by_shape", OUT_DIR)

### Lag-response shapes ----
# Lag curves at the cold and hot points, relative to the reference temperature
temp_fit_lag <- map(temp_lag_specs[TEMP_LAG_COMPARE], \(lag_spec) {
  fit_cb(expo_temp, temp_lag_cols, temp_var_specs[[TEMP_ER]], lag_spec)
})
temp_pred_lag <- map(temp_fit_lag, temp_predict)

save_plot(plot_er(temp_pred_lag, xlab = TEMP_XLAB, vline = TEMP_MMT),
          "temp_er_by_lag_spec", OUT_DIR)
save_plot(plot_lag(temp_pred_lag, at = temp_pts,
                   at_labels = c("Cold (5th percentile)", "Hot (95th percentile)")),
          "temp_lag_curves_by_lag_spec", OUT_DIR, width = 8)

### Model-based vs county-clustered standard errors ----
# As for PM2.5: same coefficients, only the CIs change. temp_fit above is the
# model-based fit of the same specification.
temp_fit_se <- list(
  "Model-based SE" = temp_fit,
  "County-clustered SE" = fit_cb(expo_temp, temp_lag_cols,
                                 temp_var_specs[[TEMP_ER]],
                                 temp_lag_specs[[TEMP_LAG]],
                                 cluster = "county_fips")
)
save_plot(plot_er(map(temp_fit_se, temp_predict), xlab = TEMP_XLAB,
                  vline = TEMP_MMT),
          "temp_er_clustered_vs_model_se", OUT_DIR)

# RR at the cold and hot points vs the reference temperature
temp_rr_se <- imap(temp_fit_se, \(m, nm) {
  mutate(rr_at(m, cen = TEMP_MMT, at = temp_pts), model = nm, .before = 1)
}) |>
  list_rbind()
temp_rr_se

write_csv(temp_rr_se, file.path(OUT_DIR, "temp_rr_se_comparison.csv"))

## Step 5: temperature final model ----
# Refit in the final analysis with
#   spec <- load_model_spec("temp_min"); fit_from_spec(expo_temp, spec)
temp_final_spec <- make_spec(
  name = "temp_min",
  lag_cols = temp_lag_cols,
  argvar = temp_var_specs[[TEMP_ER]],
  arglag = temp_lag_specs[[TEMP_LAG]],
  cluster = "county_fips",
  cen = TEMP_MMT,
  at = temp_pts,
  notes = paste0("Exposure-response ", TEMP_ER, ", lag-response ", TEMP_LAG,
                 ", lags 0-14; centered at the minimum-risk temperature; ",
                 "SEs clustered by county; summer months excluded")
)
save_model_spec(temp_final_spec, OUT_DIR)

temp_final <- fit_from_spec(expo_temp, load_model_spec("temp_min", OUT_DIR))
temp_final_rr <- rr_at(temp_final, cen = TEMP_MMT, at = temp_pts)
temp_final_rr

write_csv(temp_final_rr, file.path(OUT_DIR, "temp_final_rr.csv"))
