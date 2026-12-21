#' Main effect of PM2.5 on respiratory visits (school-year months), for all
#' visits and split by visit type (ED visits vs inpatient), by age band and by
#' diagnosis group, plus the lag structure. The model is not written out here:
#' it is the saved final specification (03_model_building.R), refit with the
#' shared helpers, so the main effects, the effect modification (05), the
#' stratified (06) and the sensitivity (07) analyses all run the same model.
#' Run after 03_model_building.R and 01_build_analytic_dataset.R; needs the
#' encrypted drive mounted.
#' Output: results/analytic/main_effects/ (CSVs; figures are made by 11_make_forest_plots.R)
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

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
OUT_DIR <- here("results", "analytic", "main_effects")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# The model is the saved specification of 03_model_building.R (PM2.5 lags,
# exposure-response and lag-response shapes, temperature adjustment, county
# clustering, reference value and contrast). Change it there, not here.
pm_spec <- load_model_spec("pm25")
print_model_spec(pm_spec)
AT_PM <- pm_spec$cen + pm_spec$per   # the contrast: cen -> cen + per
PM_LAGS <- pm_spec$lag_cols
TEMP_LAGS <- unname(unlist(purrr::map(pm_spec$adjust, "lag_cols")))

## ===============================================
#' Data ----
## ===============================================

# One row per case day or control day: matched set, case flag, date, county (for
# clustering), visit type (inpt: 1 inpatient stay, 0 ED visit), age and the lags
dat <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, inpt, age, resp_group,
         all_of(PM_LAGS), all_of(TEMP_LAGS)) |>
  collect() |>
  as_tibble() |>   # arrow can return a data.table
  mutate(age = as.integer(age))   # stored as text; the age bands are integers

# Rows kept: PM2.5 present, and September-June only (school is out in July and
# August; sensitivity analysis 07 keeps them). The model also needs every
# temperature lag; fit_cb() drops rows missing one before fitting.
dat <- dat |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

# Age bands (AGE_BANDS, analysis_run.R) follow school level. Age is the same on
# every day of a matched set (sets are matched on age), and so are the visit type
# (`inpt`) and the diagnosis, so splitting by any of them never breaks a set.
AGE_BANDS <- c(list("All ages" = 5:17), AGE_BANDS)

# Diagnosis groups (same as 06_stratified.R): clinically distinct mechanisms.
# Influenza is its own group (epidemic, seasonal); URI is kept apart from lower
# respiratory infection.
DX_GROUPS <- list(
  "All respiratory"             = NULL,
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Respiratory symptoms"        = "resp_symptoms"
)

# Every visit type (all visits, ED visits, inpatient) is fit overall, within each
# age band and within each diagnosis group: 3 + 3 x 3 + 5 x 3 = 27 models. Age
# and diagnosis are not crossed with each other (too many small cells).
fits <- bind_rows(
  expand_grid(visit = names(VISIT_TYPES), age_band = "All ages",
              dx_group = "All respiratory"),
  expand_grid(visit = names(VISIT_TYPES), age_band = names(AGE_BANDS)[-1],
              dx_group = "All respiratory"),
  expand_grid(visit = names(VISIT_TYPES), age_band = "All ages",
              dx_group = names(DX_GROUPS)[-1])
) |>
  mutate(
    stratum = case_when(age_band != "All ages" ~ age_band,
                        dx_group != "All respiratory" ~ dx_group,
                        .default = "All ages, all respiratory"),
    label = if_else(stratum == "All ages, all respiratory", visit,
                    paste0(visit, ", ", stratum)),
    data = pmap(list(visit, age_band, dx_group), \(v, a, g) {
      d <- filter(filter_visit(dat, v), age %in% AGE_BANDS[[a]])
      if (g != "All respiratory") d <- filter(d, resp_group %in% DX_GROUPS[[g]])
      d
    })
  ) |>
  # base model (no stratification) once per visit type: it is the "All ages" row
  distinct(label, .keep_all = TRUE)

## ===============================================
#' Fit and predict ----
## ===============================================

# One model per visit type x stratum (age band or diagnosis group): refit the
# saved specification, then predict the rate ratio for cen -> cen + per from the
# PM2.5 coefficients. Only the predictions and counts are kept (not the models or
# cross-bases, which are large).
preds <- list()
counts <- list()

for (i_fit in seq_len(nrow(fits))) {
  v <- fits$label[i_fit]
  message("  ", v)
  m <- fit_from_spec(fits$data[[i_fit]], pm_spec)
  preds[[v]] <- predict_cb(m, cen = pm_spec$cen, at = AT_PM)
  counts[[v]] <- tibble(n_cases = m$fit$nevent, n_rows = m$fit$n,
                        n_clusters = m$n_clusters)
}

## ===============================================
#' Results ----
## ===============================================

# Rate ratio per pm_spec$per, cumulative over lags ----
# n_clusters = counties the county-clustered variance rests on (few = optimistic)
main_effects <- imap(preds, \(p, v) {
  bind_cols(tibble(label = v), counts[[v]],
            tibble(rr = p$allRRfit, lo = p$allRRlow, hi = p$allRRhigh))
}) |>
  list_rbind() |>
  left_join(select(fits, label, visit, age_band, dx_group, stratum), by = "label") |>
  relocate(visit, age_band, dx_group) |>
  mutate(rr_ci = sprintf("%.2f (%.2f, %.2f)", rr, lo, hi))
print(main_effects)
write_csv(main_effects, file.path(OUT_DIR, "pm25_main_effects.csv"))

# Rate ratio at each lag ----
# Same models and predictions: the columns of matRRfit are the lags. The
# cumulative RR above combines these on the log scale.
n_lags <- length(PM_LAGS)
lag_effects <- imap(preds, \(p, v) {
  tibble(label = v, lag = seq_len(n_lags) - 1L, rr = p$matRRfit[1, ],
         lo = p$matRRlow[1, ], hi = p$matRRhigh[1, ])
}) |>
  list_rbind() |>
  left_join(select(fits, label, visit, age_band, dx_group, stratum), by = "label") |>
  relocate(visit, age_band, dx_group)
print(lag_effects, n = Inf)
write_csv(lag_effects, file.path(OUT_DIR, "pm25_lag_response_by_visit_age.csv"))

## ===============================================
#' Figures ----
## ===============================================

# Plots are made from the CSVs above by 11_make_forest_plots.R, so they can be
# redrawn without refitting the models.
