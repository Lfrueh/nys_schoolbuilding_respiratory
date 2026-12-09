#' Main effect of PM2.5 on respiratory visits (school-year months), for all
#' visits and split by visit type (ED visits vs inpatient), plus the lag
#' structure. The model is written out in this script (no model helpers): a
#' distributed-lag PM2.5 cross-basis adjusted for a temperature cross-basis, in a
#' time-stratified case-crossover design.
#' Run after 01_build_analytic_dataset.R; needs the encrypted drive mounted.
#' Output: results/analytic/main_effects/ (CSVs and figures)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dlnm)
library(tidyverse)
library(here)
library(survival)
library(arrow)
library(ggtext)   # element_markdown(): bold group names in axis labels

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "visualization.R"))   # plots only

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
OUT_DIR <- here("results", "analytic", "main_effects")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ===============================================
#' Model specification ----
## ===============================================

# Chosen in 03_model_building.R; written out here so the script says what it
# runs. Temperature only (no humidity): humidity is collinear with temperature
# and was not chosen.
#   Design:    time-stratified case-crossover, conditional logistic regression
#              (clogit, Efron ties: needed for cluster(), same coefficients as
#              "exact" with one case per set), strata = matched set
#   Exposure:  PM2.5 lags 0-6, linear exposure-response x natural spline
#              lag-response (3 df)
#   Adjusted:  mean temperature lags 0-6, natural spline (3 df) in both the
#              exposure and lag dimension (a cross-basis)
#   Variance:  robust, clustered by county
PM_LAGS <- paste0("pm25_lag", 0:6)
TEMP_LAGS <- paste0("temp_mean_lag", 0:6)

# Chosen in 03_model_building.R
PM_ARGVAR <- list(fun = "lin")
PM_ARGLAG <- list(fun = "ns", df = 3)
TEMP_ARGVAR <- list(fun = "ns", df = 3)
TEMP_ARGLAG <- list(fun = "ns", df = 3)

PM_REF <- 6   # ug/m3 the rate ratios are measured against
PM_PER <- 5   # headline contrast: PM_REF to PM_REF + PM_PER (linear, so per-5 unit increase)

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
  mutate(age = as.integer(age))   # stored as text; the age bands below are integers

# Rows kept: PM2.5 present, and September-June only (school is out in July and
# August; sensitivity analysis 07 keeps them). The model also needs every
# temperature lag, so rows missing one are dropped before fitting.
dat <- dat |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

# Age bands follow school level (roughly elementary, middle, high). Age is the
# same on every day of a matched set (sets are matched on age), so splitting by
# age never breaks a set either.
AGE_BANDS <- list("All ages" = 5:17, "Ages 5-9" = 5:9, "Ages 10-13" = 10:13,
                  "Ages 14-17" = 14:17)

# Visit type x age band. `inpt` is also constant within a matched set.
VISIT_TYPES <- list("All visits" = c(0, 1), "ED visits" = 0, "Inpatient" = 1)

# Diagnosis groups (same as 06_stratified.R): clinically distinct mechanisms.
# Influenza is its own group (epidemic, seasonal); URI is kept apart from lower
# respiratory infection. Diagnosis is also constant within a matched set.
DX_GROUPS <- list(
  "All respiratory"             = NULL,
  "Asthma & rhinitis"           = c("asthma", "rhinitis"),
  "Upper respiratory infection" = "acute_uri",
  "Lower respiratory infection" = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Influenza"                   = "influenza",
  "Other (symptoms, failure)"   = c("resp_symptoms", "resp_failure")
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
      d <- filter(dat, inpt %in% VISIT_TYPES[[v]], age %in% AGE_BANDS[[a]])
      if (g != "All respiratory") d <- filter(d, resp_group %in% DX_GROUPS[[g]])
      d
    })
  ) |>
  # base model (no stratification) once per visit type: it is the "All ages" row
  distinct(label, .keep_all = TRUE)

## ===============================================
#' Fit and predict ----
## ===============================================

# One model per visit type x stratum (age band or diagnosis group). For each: build the PM2.5 and temperature
# cross-bases from the lag columns, fit the conditional logistic model, then
# predict the rate ratio for PM_REF -> PM_REF + PM_PER from the PM2.5
# coefficients (the first ones in the model).
at_pm <- PM_REF + PM_PER
models <- list()
preds <- list()

for (i_fit in seq_len(nrow(fits))) {
  v <- fits$label[i_fit]
  message("  ", v)
  d <- fits$data[[i_fit]]
  d <- d[complete.cases(d[c(PM_LAGS, TEMP_LAGS)]), ]

  pm_cb <- crossbasis(as.matrix(d[PM_LAGS]), argvar = PM_ARGVAR, arglag = PM_ARGLAG)
  temp_cb <- crossbasis(as.matrix(d[TEMP_LAGS]), argvar = TEMP_ARGVAR, arglag = TEMP_ARGLAG)

  m <- clogit(case ~ pm_cb + temp_cb + strata(stratum_id) + cluster(county_fips),
              data = d, method = "efron")

  # PM2.5 coefficients are the first ncol(pm_cb); vcov() is the robust one
  i <- seq_len(ncol(pm_cb))
  preds[[v]] <- crosspred(pm_cb, coef = coef(m)[i], vcov = vcov(m)[i, i],
                          model.link = "log", cen = PM_REF, at = at_pm)
  models[[v]] <- m
}

## ===============================================
#' Results ----
## ===============================================

# Rate ratio per PM_PER, cumulative over lags ----
main_effects <- imap(preds, \(p, v) {
  tibble(label = v, n_cases = models[[v]]$nevent, n_rows = models[[v]]$n,
         rr = p$allRRfit, lo = p$allRRlow, hi = p$allRRhigh)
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
lag_effects <- imap(preds, \(p, v) {
  tibble(label = v, lag = 0:6, rr = p$matRRfit[1, ],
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

xlab_rr <- bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5])

# Visit type is shown by shape: all visits = circle, ED visits = square,
# inpatient = diamond
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)
fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE)

# x axis for the forest plots: rate ratios on a log scale (a move from 0.5 to 1
# is the same size as 1 to 2), with ticks at round RR values inside the plotted
# range and light vertical gridlines so effect sizes can be read off the plot.
rr_axis <- rr_log_axis()   # visualization.R

# Main effect: all ages, all respiratory
main_plot <- main_effects |>
  filter(dx_group == "All respiratory", age_band == "All ages") |>
  mutate(visit = factor(visit, levels = names(VISIT_TYPES)),
         # N = cases in that model, shown on the axis
         visit_lab = sprintf("**%s**<br>(N = %s)", visit, fmt_n(n_cases))) |>
  ggplot(aes(rr, visit_lab, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 1,
                  linewidth = 0.8) +
  scale_shape_manual(values = VISIT_SHAPES, guide = "none") +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_markdown(colour = "black"))
main_plot <- main_plot + rr_axis
print(main_plot)
save_plot(main_plot, "pm25_main_effects", OUT_DIR, width = 6, height = 3.5)

# By diagnosis: one forest plot, diagnosis groups on the axis, visit type by
# shape. The axis label carries each visit type's N.
dx_plot <- main_effects |>
  filter(dx_group != "All respiratory" & visit != "All visits") |>
  mutate(visit = factor(visit, levels = names(VISIT_TYPES))) |>
  group_by(dx_group) |>
  mutate(dx_lab = paste0("**", dx_group, "**<br>(", paste0(visit, " N = ", fmt_n(n_cases),
                                                  collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(dx_lab = factor(dx_lab, levels = unique(dx_lab[order(match(dx_group, names(DX_GROUPS)))]))) |>
  ggplot(aes(rr, dx_lab, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 1,
                  linewidth = 0.8,
                  position = position_dodge(width = 0.5)) +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(legend.position = "bottom", axis.text.y = element_markdown(colour = "black"))
dx_plot <- dx_plot + rr_axis
print(dx_plot)
save_plot(dx_plot, "pm25_main_effects_bydx", OUT_DIR, width = 7.5, height = 9)

# By age band: same layout as the diagnosis plot
age_plot <- main_effects |>
  filter(dx_group == "All respiratory", age_band != "All ages", visit != "All visits") |>
  mutate(visit = factor(visit, levels = names(VISIT_TYPES))) |>
  group_by(age_band) |>
  mutate(age_lab = paste0("**", age_band, "**<br>(", paste0(visit, " N = ", fmt_n(n_cases),
                                                  collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(age_lab = factor(age_lab, levels = unique(age_lab[order(match(age_band, names(AGE_BANDS)))]))) |>
  ggplot(aes(rr, age_lab, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 1,
                  linewidth = 0.8,
                  position = position_dodge(width = 0.5)) +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(legend.position = "bottom", axis.text.y = element_markdown(colour = "black"))
age_plot <- age_plot + rr_axis
print(age_plot)
save_plot(age_plot, "pm25_main_effects_byage", OUT_DIR, width = 7.5, height = 5.5)

# plot_lag() (visualization.R) draws one lag-response line per named prediction.
# Figures: visit types overall, then age bands and diagnosis groups per visit type.
lag_sets <- list(
  by_visit = filter(fits, stratum == "All ages, all respiratory") |> mutate(line = visit)
)
# one figure per visit type for age bands and for diagnosis groups
for (v in names(VISIT_TYPES)) {
  tag <- str_replace_all(tolower(v), " ", "_")
  lag_sets[[paste0("by_age_", tag)]] <- filter(fits, visit == v, dx_group == "All respiratory") |>
    mutate(line = age_band)
  lag_sets[[paste0("by_dx_", tag)]] <- filter(fits, visit == v, age_band == "All ages",
                                              dx_group != "All respiratory") |>
    mutate(line = dx_group)
}
for (nm in names(lag_sets)) {
  lab <- lag_sets[[nm]]
  # Shapes always mark visit type (square = ED visits, diamond = inpatient). When
  # the lines are the visit types, shapes are per line; otherwise one shape for
  # all lines (colours then mark age band or diagnosis).
  shapes <- if (n_distinct(lab$visit) > 1) VISIT_SHAPES[lab$visit] else VISIT_SHAPES[[lab$visit[1]]]
  lag_plot <- plot_lag(set_names(preds[lab$label], lab$line), at = at_pm, at_labels = "",
                       ylab = xlab_rr, xlab = "Lag (days after exposure)", shapes = shapes) +
    theme(legend.position = "bottom", strip.text = element_blank())
  print(lag_plot)
  save_plot(lag_plot, paste0("pm25_lag_response_", nm), OUT_DIR, width = 6.5, height = 5)
}
