#' Effect modification of the PM2.5 association by building conditions: the
#' primary analysis (school-year months, assignment method D, all respiratory
#' visits), for all visits and split by ED visits vs inpatient. Five binary
#' building conditions and two ordinal counts (0, 1, 2+). The model is written
#' out in this script (no model helpers); forest plots and Table 2 follow.
#' Run after 01_build_analytic_dataset.R and 04_main_effects.R; needs the
#' encrypted drive mounted.
#' Output: results/analytic/effect_modification/ (CSVs, figures, Table 2)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dlnm)
library(tidyverse)
library(here)
library(survival)
library(arrow)
library(ggtext)   # element_markdown(): bold visit names in axis labels

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "visualization.R"))   # plots only

LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")
OUT_DIR <- here("results", "analytic", "effect_modification")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Building conditions (non-HVAC). water_intrusion_any is any leak; mold is
# exploratory. Method D gives each cell one school, so flags are 0/1.
# moisture_poor is already the adjusted flag (Fair with 2+ other moisture signs
# is downgraded to Poor in nysed_bcs_2005_2015); there is no moisture_poor_adj
# column. ventilation_poor_adj is the same idea for ventilation.
METHOD <- "D"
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

## ===============================================
#' Model specification ----
## ===============================================

# Same as the main effects (04_main_effects.R), chosen in 03_model_building.R:
#   Design:    time-stratified case-crossover, conditional logistic regression
#              (clogit, Efron ties), strata = matched set
#   Exposure:  PM2.5 lags 0-6, linear exposure-response x natural spline
#              lag-response (3 df)
#   Adjusted:  mean temperature lags 0-6, natural spline (3 df) in both
#              dimensions (temperature only, no humidity)
#   Variance:  robust, clustered by county
# Effect modification adds the PM2.5 cross-basis multiplied by the building
# condition. There is no main effect of the condition: it is constant within a
# matched set (same block group, age and school year), so the strata absorb it.
PM_LAGS <- paste0("pm25_lag", 0:6)
TEMP_LAGS <- paste0("temp_mean_lag", 0:6)
PM_ARGVAR <- list(fun = "lin")
PM_ARGLAG <- list(fun = "ns", df = 3)
TEMP_ARGVAR <- list(fun = "ns", df = 3)
TEMP_ARGLAG <- list(fun = "ns", df = 3)
PM_REF <- 6
PM_PER <- 5

## ===============================================
#' Data ----
## ===============================================

# Cases and controls with exposures ----
# One row per case day or control day: matched set, case flag, date, county (for
# clustering), visit type (inpt: 1 inpatient stay, 0 ED visit) and the lags
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, inpt,
         all_of(PM_LAGS), all_of(TEMP_LAGS)) |>
  collect() |>
  as_tibble()   # arrow can return a data.table

# Rows kept: PM2.5 present and September-June only (school is out in July and
# August; sensitivity analysis 07 keeps them)
expo <- expo |>
  filter(!is.na(pm25_lag0), !lubridate::month(ccdate) %in% c(7, 8))

## Building conditions (method D) ----
# Joined on matched set and date: the building rows have the same case and
# control days as analytic_aim2. A condition is constant within a matched set.
mods <- open_dataset(BCS_PATH) |>
  filter(bcs_method == METHOD) |>
  select(stratum_id, ccdate, all_of(c(EM_VARS, COUNT_VARS))) |>
  collect() |>
  as_tibble()

dat <- left_join(expo, mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == nrow(expo))   # the join must not add or drop rows

## Binary conditions ----
# ~1% of cells have a school with several buildings (then a floor-area share):
# "poor" when at least BINARY_CUT of the school's area is poor. Missing stays
# missing. The ordinal counts are cut to 0, 1, 2+ at the model step.
BINARY_CUT <- 0.5
dat <- dat |>
  mutate(across(all_of(EM_VARS), \(x) as.integer(x >= BINARY_CUT)))

## One sample for all conditions ----
# Matched sets whose school has no value for a building condition are dropped when
# the analytic data are built (01_build_analytic_dataset.R), so all models here and
# the main effects use the same cases.
stopifnot("building conditions still missing: rerun 01_build_analytic_dataset.R" =
            !anyNA(dat[c(EM_VARS, COUNT_VARS)]))

visit_data <- list(
  "All visits" = dat,
  "ED visits"  = filter(dat, inpt == 0),
  "Inpatient"  = filter(dat, inpt == 1)
)

## ===============================================
#' Fit and predict ----
## ===============================================

# Levels of each condition ----
# Each condition becomes indicator columns for its levels above the reference:
# a binary flag is one indicator (present); an ordinal count has two (1 and 2+).
# Each indicator gets its own interaction with the PM2.5 cross-basis.
conditions <- c(
  map(set_names(EM_VARS), \(v) list(labels = c("Absent", "Present"))),
  map(set_names(COUNT_VARS), \(v) list(labels = c("0", "1", "2+")))
)

# Fit ----
# One model per visit type x condition (3 x 7), each refit with the temperature
# adjustment on millions of rows, so this takes a while. For each:
#   1. indicator columns and the PM2.5 x indicator interaction columns
#   2. conditional logistic regression
#   3. rate ratio per PM_PER (cumulative over lags) at every level, from the
#      PM2.5 coefficients plus that level's interaction coefficients
#   4. ratio of rate ratios of each level vs the reference, and one joint Wald
#      test of all of the condition's interaction coefficients
at_pm <- PM_REF + PM_PER
em_rr <- list()      # rate ratio at each level
em_ratio <- list()   # ratio of rate ratios vs the reference level

for (v in names(visit_data)) {
  for (cond in names(conditions)) {
    message("  ", v, " / ", cond)
    labs <- conditions[[cond]]$labels
    d <- visit_data[[v]]
    d <- d[complete.cases(d[c(PM_LAGS, TEMP_LAGS, cond)]), ]

    # 1. Indicators of the levels above the reference (counts: rounded, 2+)
    x <- if (cond %in% COUNT_VARS) pmin(round(d[[cond]]), 2L) else d[[cond]]
    ind <- map(seq_along(labs)[-1] - 1L, \(l) as.numeric(x == l))
    pm_cb <- crossbasis(as.matrix(d[PM_LAGS]), argvar = PM_ARGVAR, arglag = PM_ARGLAG)
    temp_cb <- crossbasis(as.matrix(d[TEMP_LAGS]), argvar = TEMP_ARGVAR, arglag = TEMP_ARGLAG)
    pm_plain <- matrix(as.numeric(pm_cb), nrow = nrow(pm_cb))
    pm_x <- do.call(cbind, map(ind, \(z) pm_plain * z))   # one block per indicator

    # 2. PM2.5 + PM2.5 x condition + temperature, within matched sets
    m <- clogit(case ~ pm_cb + pm_x + temp_cb + strata(stratum_id) + cluster(county_fips),
                data = d, method = "efron")

    # 3. Coefficient blocks: PM2.5 first, then one block per indicator, each as
    #    long as the cross-basis (k)
    k <- ncol(pm_cb)
    b <- coef(m)
    V <- vcov(m)   # robust
    main <- seq_len(k)
    blocks <- map(seq_along(ind), \(j) k * j + seq_len(k))

    rr_at <- function(cf, vc) {
      p <- crosspred(pm_cb, coef = cf, vcov = vc, model.link = "log",
                     cen = PM_REF, at = at_pm)
      tibble(estimate = p$allRRfit, lo = p$allRRlow, hi = p$allRRhigh)
    }
    # reference level: the PM2.5 coefficients alone
    rr_levels <- list(rr_at(b[main], V[main, main]))
    ratios <- list()
    for (j in seq_along(blocks)) {
      bl <- blocks[[j]]
      # level j: PM2.5 + interaction j (variance includes the covariance)
      rr_levels[[j + 1]] <- rr_at(b[main] + b[bl],
                                  V[main, main] + V[main, bl] + V[bl, main] + V[bl, bl])
      # ratio of RRs vs the reference: the interaction coefficients alone
      p <- crosspred(pm_cb, coef = b[bl], vcov = V[bl, bl], model.link = "log",
                     cen = PM_REF, at = at_pm)
      ratios[[j]] <- tibble(level = labs[j + 1], estimate = exp(p$allfit),
                            lo = exp(p$allfit - qnorm(0.975) * p$allse),
                            hi = exp(p$allfit + qnorm(0.975) * p$allse))
    }

    # 4. Tests of the interaction (robust variance). Headline: the cumulative
    #    ratio(s) of rate ratios, 1 df per indicator, the quantity reported
    #    above. Secondary: the joint test of all interaction coefficients, which
    #    also reacts to a different lag shape when the cumulative ratio is ~1.
    int <- unlist(blocks)
    wald <- as.numeric(t(b[int]) %*% solve(V[int, int]) %*% b[int])
    p_joint <- pchisq(wald, df = length(int), lower.tail = FALSE)
    # L: log cumulative RR (PM_REF -> at_pm) = L %*% the k coefficients of a block
    L <- vapply(seq_len(k), \(i) {
      cf <- numeric(k)
      cf[i] <- 1
      crosspred(pm_cb, coef = cf, vcov = diag(k), model.link = "log",
                cen = PM_REF, at = at_pm)$allfit
    }, numeric(1))
    Lfull <- kronecker(diag(length(blocks)), t(L))
    cum <- as.numeric(Lfull %*% b[int])
    wald_cum <- as.numeric(t(cum) %*% solve(Lfull %*% V[int, int] %*% t(Lfull)) %*% cum)
    p_int <- pchisq(wald_cum, df = length(blocks), lower.tail = FALSE)

    em_rr[[paste(v, cond)]] <- list_rbind(rr_levels) |>
      mutate(visit = v, variable = cond, level = labs, n_cases = m$nevent, .before = 1)
    em_ratio[[paste(v, cond)]] <- list_rbind(ratios) |>
      mutate(visit = v, variable = cond, p_interaction = p_int, p_joint = p_joint,
             n_cases = m$nevent, .before = 1)
  }
}
em_rr <- list_rbind(em_rr)
em_ratio <- list_rbind(em_ratio)

## ===============================================
#' Tables ----
## ===============================================

write_csv(em_rr, file.path(OUT_DIR, "pm25_em_rate_ratios.csv"))
write_csv(em_ratio, file.path(OUT_DIR, "pm25_em_ratio_of_rrs.csv"))
print(em_ratio, n = Inf)

## Table 2 ----
# One row per building condition and visit type: PM2.5 RR at each level, the
# ratio of RRs vs the reference level and the joint interaction p. The main
# effect from 04_main_effects.R is the first row of each visit type. The age-band
# and diagnosis main effects are in 04's pm25_main_effects.csv.
fmt <- \(est, lo, hi) sprintf("%.2f (%.2f, %.2f)", est, lo, hi)

main_effects <- read_csv(here("results", "analytic", "main_effects",
                              "pm25_main_effects.csv"), show_col_types = FALSE)
# 04 now also writes age-band and diagnosis strata; Table 2 needs only the
# overall (all ages, all respiratory) model per visit type
table2_main <- main_effects |>
  filter(age_band == "All ages", dx_group == "All respiratory") |>
  transmute(visit, condition = "Main effect (all schools)", level = "", rr = rr_ci,
            ratio = "", p = "", p_fdr = "", p_joint = "")

# p is the test of the cumulative ratio of rate ratios (1 df per indicator, so
# its p agrees with the ratio's interval); p_joint is the secondary joint test of
# all interaction coefficients, which also picks up lag-shape differences.
# FDR-adjusted interaction p-values (Benjamini-Hochberg): the family is the
# building conditions (binary and count) within one visit type, the same method
# as the stratified analyses (06). The raw p is kept in the table next to it.
fmt_p_tab <- \(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
fdr <- em_ratio |>
  distinct(visit, variable, p_interaction) |>
  group_by(visit) |>
  mutate(p_fdr = p.adjust(p_interaction, method = "BH")) |>
  ungroup() |>
  select(visit, variable, p_fdr)

table2_em <- em_rr |>
  group_by(visit, variable) |>
  summarize(rr = paste(fmt(estimate, lo, hi), collapse = " / "), .groups = "drop") |>
  left_join(
    em_ratio |>
      group_by(visit, variable) |>
      summarize(level = paste(level, collapse = " / "),
                ratio = paste(fmt(estimate, lo, hi), collapse = " / "),
                p = fmt_p_tab(first(p_interaction)),
                p_joint = fmt_p_tab(first(p_joint)),
                .groups = "drop"),
    by = c("visit", "variable")
  ) |>
  left_join(fdr, by = c("visit", "variable")) |>
  transmute(visit, condition = VAR_LABELS[variable], level, rr, ratio, p,
            p_fdr = fmt_p_tab(p_fdr), p_joint)

table2 <- bind_rows(table2_main, table2_em) |>
  mutate(visit = factor(visit, levels = names(visit_data))) |>
  arrange(visit, factor(condition, levels = c("Main effect (all schools)", VAR_LABELS)))
print(table2, n = Inf)
write_csv(table2, file.path(OUT_DIR, "table2_main_and_em.csv"))

## ===============================================
#' Forest plots ----
## ===============================================

xlab_rr <- bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5])

# Visit label with the number of cases, e.g. "All visits (N = 690,000)". N is the
# model's case count (the largest across conditions for that visit type, since a
# few conditions can be missing for some cases).
# markdown = TRUE puts the visit name in bold with N on its own line (needs
# element_markdown() on the axis).
visit_label <- \(d, markdown = FALSE) {
  fmt <- if (markdown) "**%s**<br>(N = %s)" else "%s (N = %s)"
  d |>
    group_by(visit) |>
    mutate(visit_lab = sprintf(fmt, first(visit),
                               format(max(n_cases), big.mark = ",", scientific = FALSE))) |>
    ungroup() |>
    mutate(visit_lab = factor(visit_lab,
                              levels = unique(visit_lab[order(factor(visit, names(visit_data)))])))
}

# Forest plots show ED visits and inpatient only (All visits is in the tables;
# three visit types made the plots too busy). Visit type is marked by shape,
# matching 04_main_effects.R: square = ED visits, diamond = inpatient.
PLOT_VISITS <- c("ED visits", "Inpatient")
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)

# Binary conditions: RR without and with ----
forest_binary <- em_rr |>
  filter(variable %in% EM_VARS, visit %in% PLOT_VISITS) |>
  mutate(level = factor(level, levels = c("Absent", "Present")),
         variable = factor(VAR_LABELS[variable], levels = VAR_LABELS),
         visit = factor(visit, levels = names(visit_data))) |>
  visit_label(markdown = TRUE) |>
  ggplot(aes(estimate, visit_lab, colour = level, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                  linewidth = 0.7, position = position_dodge(width = 0.6)) +
  facet_wrap(vars(variable), ncol = 1, scales = "free_y") +
  scale_colour_manual(values = pub_colors(2)) +
  scale_shape_manual(values = VISIT_SHAPES, guide = "none") +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(strip.text = element_text(face = "bold", hjust = 0),
        axis.text.y = element_markdown(colour = "black"))
forest_binary <- forest_binary + rr_log_axis()   # visualization.R
print(forest_binary)
save_plot(forest_binary, "forest_binary_conditions", OUT_DIR, width = 6.5, height = 8)

# Ordinal counts: RR at each count ----
forest_ord <- em_rr |>
  filter(variable %in% COUNT_VARS, visit %in% PLOT_VISITS) |>
  mutate(level = factor(level, levels = c("0", "1", "2+")),
         variable = factor(VAR_LABELS[variable], levels = VAR_LABELS),
         visit = factor(visit, levels = names(visit_data))) |>
  visit_label(markdown = TRUE) |>
  ggplot(aes(estimate, visit_lab, colour = level, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                  linewidth = 0.7, position = position_dodge(width = 0.6)) +
  facet_wrap(vars(variable), ncol = 1, scales = "free_y") +
  scale_colour_manual(values = pub_colors(3), name = "Count") +
  scale_shape_manual(values = VISIT_SHAPES, guide = "none") +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(strip.text = element_text(face = "bold", hjust = 0),
        axis.text.y = element_markdown(colour = "black"))
forest_ord <- forest_ord + rr_log_axis()   # visualization.R
print(forest_ord)
save_plot(forest_ord, "forest_ordinal_counts", OUT_DIR, width = 6.5, height = 5)

# Ratio of RRs ----
ratio_d <- em_ratio |>
  filter(variable %in% EM_VARS | level == "2+", visit %in% PLOT_VISITS) |>
  mutate(label = if_else(variable %in% COUNT_VARS,
                         paste0(VAR_LABELS[variable], ": 2+ vs 0"),
                         VAR_LABELS[variable]),
         visit = factor(visit, levels = names(visit_data))) |>
  visit_label()
# shape for each legend entry ("ED visits (N = ...)") from its visit type
ratio_shapes <- set_names(VISIT_SHAPES[as.character(
  ratio_d$visit[match(levels(ratio_d$visit_lab), ratio_d$visit_lab)])],
  levels(ratio_d$visit_lab))

forest_ratio <- ratio_d |>
  ggplot(aes(estimate, label, shape = visit_lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                  linewidth = 0.7, position = position_dodge(width = 0.6)) +
#  scale_colour_manual(values = pub_colors(length(PLOT_VISITS)), name = NULL) +
  scale_shape_manual(values = ratio_shapes, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = expression("Ratio of PM"[2.5]~"rate ratios (condition present vs absent)"),
       y = NULL) +
  theme_pub()
forest_ratio <- forest_ratio + rr_log_axis()   # visualization.R
print(forest_ratio)
save_plot(forest_ratio, "forest_ratio_of_rrs", OUT_DIR, width = 7, height = 5)
