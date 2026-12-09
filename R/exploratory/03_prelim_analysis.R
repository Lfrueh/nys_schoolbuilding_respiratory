library(dlnm)
library(gnm) # dont think i need this cause I'm doing individual CCO
library(tidyverse)
library(here)
library(survival)
library(arrow)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
## Paths ----
LF_PATH <- tryCatch(sparcs_path("lf-dissertation-data"), error = \(e) NA_character_)
HAVE_DRIVE <- !is.na(LF_PATH) && dir.exists(LF_PATH)

HEALTH_PATH <- file.path(LF_PATH, "health-only")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")

# analytic_aim2 (respiratory cases and controls with exposures) and
# analytic_bcs (the same rows with building quality) exist only after
# 01_build_analytic_dataset.R has run
HAVE_AIM2 <- HAVE_DRIVE && dir.exists(AIM2_PATH)
HAVE_BCS <- HAVE_AIM2 && dir.exists(BCS_PATH)

VARS_PATH <- here("data", "analytic_vars")
XWALK_PATH <- here("data", "crosswalks")
RES_DIR <- here("results", "data_prep", "school_crosswalks")
COV_FILE <- here("data", "ccd", "ccd_school_covariates.rds")
OE_FILE <- here("data", "ccd", "district_open_enrollment.rds")
HAVE_COV <- file.exists(COV_FILE)
HAVE_OE <- file.exists(OE_FILE)

## Constants ----
METHODS <- c("A", "B_a1_b1", "B_a1_b2", "C", "D")
METHOD_LABELS <- c(
  A = "A: district, enrollment-weighted",
  B_a1_b1 = "B1: district, enrollment + distance (beta 1)",
  B_a1_b2 = "B2: district, enrollment + distance (beta 2)",
  C = "C: nearest school",
  D = "D: tuned score, one school"
)
method_factor <- \(x) factor(x, levels = METHODS, labels = METHOD_LABELS[METHODS])

# 0/1 flags (shares for the weighted-average methods) and the covariate
BQ_FLAGS <- c("leaks_classroom", "leaks_other", "leaks_roof_active",
              "leaks_foundation", "water_intrusion_any", "mold_water_damage",
              "moisture_poor", "intake_hazard_any", "intakes_blocked",
              "dampers_not_working", "duct_debris", "intake_debris",
              "ventilation_poor_adj")
BQ_VARS <- c(BQ_FLAGS, "count_water_intrusion", "count_ventilation_faults")


# PRIMARY MODEL SPECIFICATION -----
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, bg_id, county_fips, starts_with("pm25"), starts_with("temp_min")) |>
  collect() |>
  # Make summer months flag, will restrict to school year during primary analyses
  mutate(summer_months = case_when(
    lubridate::month(ccdate) %in% c(7,8) ~ 1,
    TRUE ~ 0
  ))


expo_main <- expo |> 
  filter(!is.na(pm25_lag0)) |>
  filter(summer_months == 0)



## ===============================================
#' Main effects: choose the cross-basis (unadjusted) ----
## ===============================================

# Helpers ----
## fit_cb() ----
# One conditional logistic model with a distributed lag cross-basis for the
# exposure, plus optional adjustment terms. Only the columns the model needs
# are carried into the model data, so trying many specifications does not copy
# the exposure columns each time.
#   adjust:      named list of further cross-bases (e.g. temperature), each
#                list(lag_cols = , argvar = , arglag = )
#   adjust_cols: plain columns added as they are (e.g. "temp_min_lag0")
# Rows missing any column the model uses are dropped, so adjusted and
# unadjusted fits can be compared on the same rows through fit_cb_grid().
fit_cb <- function(data, lag_cols, argvar, arglag, adjust = NULL,
                   adjust_cols = NULL, cluster = NULL) {
  needed <- unique(c(lag_cols, unlist(purrr::map(adjust, "lag_cols")),
                     adjust_cols, cluster))
  data <- data[stats::complete.cases(data[needed]), ]
  
  cb <- dlnm::crossbasis(as.matrix(data[lag_cols]), argvar = argvar, arglag = arglag)
  d <- data[c("case", "stratum_id", adjust_cols, cluster)]
  d$cb <- cb
  
  for (nm in names(adjust)) {
    a <- adjust[[nm]]
    d[[paste0("adj_", nm)]] <- dlnm::crossbasis(
      as.matrix(data[a$lag_cols]), argvar = a$argvar, arglag = a$arglag
    )
  }
  
  # The exposure cross-basis comes first (predict_cb() relies on that).
  # cluster() makes clogit return robust (sandwich) SEs that allow errors to be
  # correlated within each cluster; the point estimates don't change.
  adj_terms <- if (length(adjust)) paste0("adj_", names(adjust))
  cluster_term <- if (!is.null(cluster)) paste0("cluster(", cluster, ")")
  f <- stats::reformulate(
    c("cb", adj_terms, adjust_cols, "strata(stratum_id)", cluster_term),
    response = "case"
  )
  list(cb = cb, fit = survival::clogit(f, data = d, method = "efron"))
}

## fit_cb_grid() ----
# Every combination of exposure-response (var_specs) and lag-response
# (lag_specs). Only the fit statistics are kept (the best model is refit with
# fit_cb()), and all models use the same rows, so AIC / BIC are comparable.
# adjust / adjust_cols as in fit_cb(); n_coef then includes the adjustment
# terms (the same in every model).
fit_cb_grid <- function(data, lag_cols, var_specs, lag_specs,
                        adjust = NULL, adjust_cols = NULL) {
  needed <- unique(c(lag_cols, unlist(purrr::map(adjust, "lag_cols")), adjust_cols))
  data <- data[stats::complete.cases(data[needed]), ]

  tidyr::expand_grid(var = names(var_specs), lag = names(lag_specs)) |>
    purrr::pmap(\(var, lag) {
      cat("Fitting exposure", var, "x lag", lag, "\n")
      fit <- fit_cb(data, lag_cols, var_specs[[var]], lag_specs[[lag]],
                    adjust, adjust_cols)$fit
      tibble::tibble(
        var = var, lag = lag, n_coef = length(stats::coef(fit)),
        AIC = stats::AIC(fit), BIC = stats::BIC(fit)
      )
    }) |>
    purrr::list_rbind() |>
    dplyr::mutate(
      # Differences from the best model; < 2 is usually "as good as the best"
      dAIC = AIC - min(AIC), dBIC = BIC - min(BIC),
      n_rows = nrow(data)
    ) |>
    dplyr::arrange(AIC)
}

## predict_cb() ----
# Exposure-response / lag-response predictions from a fit_cb() result.
# coef / vcov are passed directly (rather than the model) because the
# cross-basis is stored under the name "cb" inside the model; model.link
# "log" makes crosspred() return rate ratios. Only the exposure's own
# coefficients are used (they come first); adjustment terms are left out.
predict_cb <- function(m, cen, at = NULL, from = NULL, to = NULL, ...) {
  i <- seq_len(ncol(m$cb))
  dlnm::crosspred(m$cb, coef = stats::coef(m$fit)[i],
                  vcov = stats::vcov(m$fit)[i, i, drop = FALSE],
                  model.link = "log", cen = cen, at = at, from = from, to = to, ...)
}

## make_knot_sets() ----
# Candidate inflection points for a piecewise linear exposure-response:
# every combination of n_knots values on a grid of step `by`, from the
# `probs` quantiles of x. Outer quantiles are left out and each segment must
# hold at least `min_share` of the observations, so no slope rests on a few
# points; with two knots they must be at least `min_gap` exposure units apart.
make_knot_sets <- function(x, n_knots = 1, by = 1, probs = c(0.05, 0.95),
                           min_gap = 2, min_share = 0.05) {
  rng <- stats::quantile(x, probs, na.rm = TRUE)
  grid <- seq(ceiling(rng[[1]]), floor(rng[[2]]), by = by)
  stopifnot(length(grid) > n_knots)
  cdf <- stats::ecdf(x)

  utils::combn(grid, n_knots, simplify = FALSE) |>
    purrr::keep(\(k) {
      min(diff(c(0, cdf(k), 1))) >= min_share &&
        (n_knots == 1 || min(diff(k)) >= min_gap)
    })
}

## search_knots() ----
# Fits a linear B-spline (degree 1, i.e. piecewise linear) at every candidate
# knot set, holding the lag-response fixed (lag_spec), and ranks them by AIC.
# The grid is built from the lag 0 column (expo_col). k1 / k2 are the knot
# positions, for plot_knot_search().
search_knots <- function(data, lag_cols, lag_spec, n_knots = 1,
                         expo_col = lag_cols[1], adjust = NULL,
                         adjust_cols = NULL, ...) {
  sets <- make_knot_sets(data[[expo_col]], n_knots = n_knots, ...)
  cat(length(sets), "candidate knot sets\n")

  var_specs <- sets |>
    purrr::map(\(k) list(fun = "bs", degree = 1, knots = k)) |>
    stats::setNames(purrr::map_chr(sets, \(k) paste(k, collapse = "_")))

  fit_cb_grid(data, lag_cols, var_specs, list(lag = lag_spec),
              adjust, adjust_cols) |>
    dplyr::rename(knots = var) |>
    dplyr::mutate(
      k1 = as.numeric(sub("_.*", "", knots)),
      k2 = if (n_knots == 2) as.numeric(sub(".*_", "", knots)) else NA_real_
    ) |>
    dplyr::select(knots, k1, k2, n_coef, AIC, BIC, dAIC, dBIC, n_rows)
}

## plot_knot_search() ----
# One knot: AIC (minus the best) against the knot position; a dip shows where
# the data locate the inflection, a flat line means they do not. Two knots:
# the same on a grid of both positions (x marks the best; differences above
# `cap` are shown at the cap so the near-best models stay visible).
plot_knot_search <- function(res, cap = 20) {
  if (all(is.na(res$k2))) {
    ggplot2::ggplot(res, ggplot2::aes(k1, dAIC)) +
      ggplot2::geom_hline(yintercept = 2, linetype = "dotted") +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::labs(x = "Knot position", y = "AIC minus best AIC")
  } else {
    ggplot2::ggplot(res, ggplot2::aes(k1, k2, fill = dAIC)) +
      ggplot2::geom_tile() +
      ggplot2::geom_point(data = dplyr::slice_min(res, AIC, n = 1), shape = 4,
                          size = 3, color = "white") +
      ggplot2::scale_fill_viridis_c(direction = -1, limits = c(0, cap),
                                    oob = scales::squish) +
      ggplot2::labs(x = "Lower knot", y = "Upper knot", fill = "AIC minus\nbest AIC")
  }
}

# RR per `per` units of PM2.5 within each section, from the cumulative (lag 0-6)
# curve. `breaks` = lower limit, the knots, upper limit. Each section's RR and
# CI come from crosspred() centered at the section's lower end, then rescaled
# to `per` units (exact, because the curve is a straight line on the log scale
# within a section).
segment_rr <- function(m, breaks, per = 5) {
  purrr::map2(head(breaks, -1), tail(breaks, -1), \(a, b) {
    p <- predict_cb(m, cen = a, at = b)
    tibble::tibble(from = a, to = b, rr = p$allRRfit[[1]],
                   lo = p$allRRlow[[1]], hi = p$allRRhigh[[1]])
  }) |>
    purrr::list_rbind() |>
    dplyr::mutate(dplyr::across(c(rr, lo, hi), \(x) x^(per / (to - from))), per = per)
}



## knot_spec() ----
# Exposure-response spec for a piecewise linear fit at the knots of one
# search_knots() row, named as in its `knots` column (e.g. "5_9_15").
knot_spec <- function(knots) {
  list(fun = "bs", degree = 1, knots = as.numeric(strsplit(knots, "_")[[1]]))
}

# PM2.5 (lags 0-6), adjusted for temperature ----
# Primary analysis: PM2.5 cross-basis adjusted for a temperature cross-basis.
# Steps: (1) find the best knot placement for a piecewise linear curve,
# (2) compare that with smooth shapes and lag-responses, (3) refit and plot the
# chosen model. All models use the same rows (see fit_cb_grid()).
pm_lag_cols <- paste0("pm25_lag", 0:6)

## Temperature adjustment ----
# Daily minimum temperature over the same lags (0-6), natural splines with 3 df
# in both the exposure and the lag dimension.
temp_adj <- list(
  temp = list(lag_cols = paste0("temp_min_lag", 0:6),
              argvar = list(fun = "ns", df = 3),
              arglag = list(fun = "ns", df = 3))
)

## Step 1: knot placement for a piecewise linear curve ----
# The lag-response is held at linear while the knots are searched, so the search
# stays small; the lag shape is compared in step 2. Read the tables and plots
# (a dip = the data locate a knot there; a flat line = they do not) and accept
# more knots only for a clear gain in AIC (more than about 4 points).
pm_knots1 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 1,
                          by = 1, adjust = temp_adj)
plot_knot_search(pm_knots1)

pm_knots2 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 2,
                          by = 2, min_gap = 3, adjust = temp_adj)
plot_knot_search(pm_knots2)

pm_knots3 <- search_knots(expo_main, pm_lag_cols, list(fun = "lin"), n_knots = 3,
                          by = 2, min_gap = 3, adjust = temp_adj)
plot_knot_search(pm_knots3)

## Step 2: compare exposure-response and lag-response shapes ----
# Exposure-response: linear, natural splines (3 / 4 df), and the best piecewise
# linear fit with 1, 2 and 3 knots (top row of each search above). Lag-response:
# one common effect (const), step functions, linear, natural splines (3 / 4 df).
# Prefer fewer parameters when AIC is within about 2 of the best.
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
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4),
  integer = list(fun = "integer")
)

pm_grid <- fit_cb_grid(expo_main, pm_lag_cols, pm_var_specs, pm_lag_specs,
                       adjust = temp_adj)
pm_grid

dir.create("results/exploratory", recursive = TRUE, showWarnings = FALSE)
write_csv(pm_grid, "results/exploratory/PM_model_comparison.csv")

## Step 3: refit the chosen model and plot ----
# Edit the two names after reading pm_grid
PM_ER <- "pw3"
PM_LAG <- "ns3"

pm_best <- fit_cb(expo_main, pm_lag_cols, pm_var_specs[[PM_ER]],
                  pm_lag_specs[[PM_LAG]], adjust = temp_adj)

# Trim prediction range to avoid extreme and unstable values
pm_range <- quantile(expo_main$pm25_lag0, c(0.01, 0.99))

pm_best_pred <- predict_cb(pm_best, cen = 6, by = 0.5,
                           from = pm_range[[1]], to = pm_range[[2]])

plot(pm_best_pred, "overall", main = "Overall (cumulative), adjusted for temperature")
for (l in 0:4) plot(pm_best_pred, lag = l, main = paste0("lag", l))

# RR per 5 ug/m3 within each section of a piecewise linear curve
pm_knots <- pm_var_specs[[PM_ER]]$knots
if (!is.null(pm_knots) && identical(pm_var_specs[[PM_ER]]$degree, 1)) {
  segment_rr(pm_best, c(pm_range[[1]], pm_knots, pm_range[[2]]), per = 5)
}

# > quantile(expo_main$pm25_lag0, seq(0.1,1,0.1))
# 10%   20%   30%   40%   50%   60%   70%   80%   90%  100% 
#   2.90  3.77  4.55  5.35  6.24  7.28  8.57 10.37 13.41 66.82 

# For pw3:
# A tibble: 4 × 6
# from    to    rr    lo    hi   per
# <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>
# 1  1.52   5   1.22  1.17   1.28     5
# 2  5      9   1.00  0.973  1.04     5
# 3  9     15   1.15  1.12   1.18     5
# 4 15     23.8 0.989 0.968  1.01     5


# For linear:
# is it worth just taking the simpler model?? to get one estimate
# would make EMM analysis way easier.
# > pm_best_pred$allRRfit["11.1"]
# 11.1 
# 1.067242 
# > pm_best_pred$allRRlow["11.1"]
# 11.1 
# 1.059969 
# > pm_best_pred$allRRhigh["11.1"]
# 11.1 
# 1.074565 


pm_best <- fit_cb(expo_main |> filter(pm25_lag0>1.5 & pm25_lag0<24), pm_lag_cols, pm_var_specs[[PM_ER]],
                  pm_lag_specs[["lin"]], adjust = temp_adj, cluster ="county_fips")

# Trim prediction range to avoid extreme and unstable values
pm_range <- quantile(expo_main$pm25_lag0, c(0.01, 0.99))

pm_best_pred <- predict_cb(pm_best, cen = 6, by = 0.5,
                           from = pm_range[[1]], to = pm_range[[2]])

plot(pm_best_pred, "overall", main = "Overall (cumulative), adjusted for temperature")
plot(pm_best_pred, var = 10.6)

pm_best_pred$allRRfit["11.1"]
pm_best_pred$allRRlow["11.1"]
pm_best_pred$allRRhigh["11.1"]

# TRIMMED RESULTS
# PM linear model re-fit on PM between 1.5 to 24 (trimming 1st and 99th ptiles)
# > pm_best_pred$allRRfit["11.1"]
# 11.1 
# 1.073307 
# > pm_best_pred$allRRlow["11.1"]
# 11.1 
# 1.065625 
# > pm_best_pred$allRRhigh["11.1"]
# 11.1 
# 1.081045 

# Temperature, daily minimum (lags 0-14) ----
temp_lag_cols <- paste0("temp_min_lag", 0:14)

# Exposure-response: ns with 2-4 df (the relationship is expected to be
# U-shaped, so a linear term is only a reference). Lag-response: as for PM2.5,
# plus splines with knots evenly spaced on the log scale of lag (more
# flexibility at the short lags).
temp_var_specs <- list(
  lin = list(fun = "lin"),
  ns2 = list(fun = "ns", df = 2),
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4)
)
temp_lag_specs <- list(
  const = list(fun = "strata", df = 1),
  lin = list(fun = "lin"),
  ns2 = list(fun = "ns", df = 2),
  ns3 = list(fun = "ns", df = 3),
  ns4 = list(fun = "ns", df = 4),
  log3 = list(fun = "ns", knots = dlnm::logknots(14, 3)),
  log4 = list(fun = "ns", knots = dlnm::logknots(14, 4))
)

# expo_main drops rows with no PM2.5 (pm25_lag0), which is not needed for
# temperature; rebuild from expo with the same summer-months rule instead
expo_temp <- expo |>
  filter(summer_months == 0)

temp_grid <- fit_cb_grid(expo_temp, temp_lag_cols, temp_var_specs, temp_lag_specs)
temp_grid

# Refit the chosen specification; cen is a placeholder (the median), replace it
# with the minimum-risk temperature of the fitted curve
temp_best <- fit_cb(
  expo_temp[stats::complete.cases(expo_temp[temp_lag_cols]), ], temp_lag_cols,
  temp_var_specs[["ns3"]], temp_lag_specs[["ns3"]]
)
temp_best_pred <- predict_cb(temp_best, cen = median(expo_temp$temp_min_lag0, na.rm = TRUE),
                             by = 0.5)
plot(temp_best_pred, "overall")
plot(temp_best_pred, "slices", var = 0)

###### Later...don't work on this yet, just leave as a placeholder.

# Effect modification, once main effects are understood
# Need a way to simply explore how the BQ vars (specific to PM vs temp analyses) modify main effects
# Intxn term will do--perhaps for C/D methods it's categorical based on closest school, for A/B methods
# could either be continuous or could be like quartiles??
bq_cases <- map(METHODS, \(m) {
    open_dataset(BCS_PATH) |>
    filter(bcs_method) |>
    select(stratum_id, ccdate, bcs_method, age_cat, resp_icd_cat, resp_group, asthma_exacerbation, grade, all_of(BQ_VARS)) |>
    collect()
}) |>
  list_rbind() |>
  inner_join(expo, by = c("stratum_id", "ccdate")) |>
  mutate(method = method_factor(bcs_method),
         season = if_else(month(ccdate) %in% 5:9, "May-Sep", "Oct-Apr"))






