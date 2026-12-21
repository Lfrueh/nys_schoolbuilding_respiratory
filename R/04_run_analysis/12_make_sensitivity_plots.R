#' Forest plots of the sensitivity analyses, made from the CSVs written by
#' 07_sensitivity.R (so the models do not have to be refit and the encrypted drive is
#' not needed): the PM2.5 main effect by scenario, the ratio of rate ratios by scenario
#' for each building condition, and the Method A ratio of rate ratios.
#' Run after 07_sensitivity.R.
#' Output: results/analytic/sensitivity/*.png
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(here)
library(ggtext)   # element_markdown(): bold primary analysis in axis labels

source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "building_conditions.R"))

OUT_DIR <- here("results", "analytic", "sensitivity")
# PM2.5 contrast of the models (04_main_effects.R: PM_PER)
PM_PER <- 5

## ===============================================
#' Imports ----
## ===============================================

main_all <- read_csv(file.path(OUT_DIR, "sensitivity_main_effects.csv"), show_col_types = FALSE)
ratio_tab <- read_csv(file.path(OUT_DIR, "sensitivity_ratio_of_rrs.csv"), show_col_types = FALSE)

## ===============================================
#' Scenario labels and order ----
## ===============================================

# Labels and order are set here, not in 07, so the plots can be redrawn without
# refitting. Order: primary; calendar period; model specification (temperature,
# months, lag window, variance, lag-response, exposure-response); assignment
# methods; observed values only; Method A last (a different scale, see below).
# "Lags 0-6, rows with lags to 14" is only a same-rows check for the 0-14 window
# and is not plotted.
SCENARIO_LABELS <- c(
  "Variance not clustered by county" = "Un-clustered variance",
  "Best-AIC model (piecewise exposure, poly 2 lags)" =
    "Piecewise linear exposure, 2nd degree polynomial lags",
  "High-confidence building match" = "High confidence building-to-school match",
  "High-confidence district assignment" = "High confidence district-to-case assignment")
relabel <- \(x) recode(x, !!!SCENARIO_LABELS)

SCENARIO_ORDER <- c(
  "Primary model",
  "2005-2009", "2010-2014", "2015-2019",
  "No temperature adjustment", "All months (incl. July-August)",
  "Weekday cases only (no weekends)", "Lags 0-14",
  "Un-clustered variance", "Variance clustered by district (not county)",
  "Unconstrained lag-response (linear exposure)",
  "Piecewise linear exposure, 2nd degree polynomial lags",
  "High confidence building-to-school match",
  "High confidence district-to-case assignment",
  "Closed enrollment districts only",
  "De facto assignments only (one school for the age)",
  "Assign nearest school",
  "Observed BCS values only (no filled)",
  "Method A (district enrollment-weighted)")

main_all <- main_all |>
  mutate(scenario = relabel(scenario)) |>
  filter(!str_starts(scenario, "Lags 0-6, rows"))
ratio_tab <- ratio_tab |>
  mutate(scenario = relabel(scenario)) |>
  filter(!str_starts(scenario, "Lags 0-6, rows"))

# A scenario missing from the order (e.g. a new one added to 07) goes before Method A
# so it is not silently dropped from the plots
present <- union(main_all$scenario, ratio_tab$scenario)
extra <- setdiff(present, SCENARIO_ORDER)
if (length(extra) > 0) warning("Scenarios not in SCENARIO_ORDER: ", toString(extra))
scenario_levels <- c(SCENARIO_ORDER[SCENARIO_ORDER != "Method A (district enrollment-weighted)"],
                     extra, "Method A (district enrollment-weighted)") |>
  intersect(present)

## ===============================================
#' Plots ----
## ===============================================

# ED visits vs inpatient by shape; All visits is in the tables only.
PLOT_VISITS <- c("ED visits", "Inpatient")
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)

primary <- scenario_levels[1]
# bold the primary analysis (markdown, needs element_markdown() on the axis)
scenario_lab <- \(x) factor(if_else(x == primary, paste0("**", x, "**"), x),
                            levels = if_else(scenario_levels == primary,
                                             paste0("**", primary, "**"), scenario_levels))

## ===============================================
#' Main effect by scenario ----
## ===============================================

# ED visits vs inpatient by shape; All visits is in the tables only.
main_plot <- main_all |>
  filter(visit %in% PLOT_VISITS) |>
  mutate(scenario = scenario_lab(scenario),
         visit = factor(visit, levels = PLOT_VISITS)) |>
  ggplot(aes(rr, scenario, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6, reverse = TRUE)) +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom") +
  rr_log_axis()
print(main_plot)
save_plot(main_plot, "sensitivity_main_effects", OUT_DIR, width = 7.5, height = 6)

## ===============================================
#' Ratio of RRs by scenario: one figure per building condition ----
## ===============================================

# Method A's ratio is per +0.10 in a share, a different scale from the 0/1 contrast
# of the other analyses, so it is left out here and has its own figure below.
ratio_main <- ratio_tab |>
  filter(visit %in% PLOT_VISITS, !str_detect(scenario, "^Method A"))

plot_one_condition <- function(d) {
  lab <- d$label[1]
  p <- d |>
      mutate(scenario = scenario_lab(scenario),
           visit = factor(visit, levels = PLOT_VISITS)) |>
    ggplot(aes(estimate, scenario, shape = visit)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6, reverse = TRUE)) +
    scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(title = lab,
         x = expression("Ratio of PM"[2.5]~"rate ratios"),
         subtitle = if (str_detect(lab, "issues|defects")) "2+ issues vs 0" else "Condition present vs absent",
         y = NULL) +
    theme_pub() +
    theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom",
          plot.title = element_text(face = "bold")) +
    rr_log_axis()
  print(p)
  slug <- str_replace_all(str_to_lower(lab), "[^a-z0-9]+", "_") |> str_remove("_$")
  save_plot(p, paste0("sensitivity_ratio_of_rrs_", slug), OUT_DIR, width = 7.5, height = 6)
  invisible(p)
}
ratio_plots <- ratio_main |> group_split(label) |> map(plot_one_condition)

## ===============================================
#' Method A: ratio of RRs per +0.10 in the share ----
## ===============================================

# Conditions on the axis; ED visits vs inpatient by shape, with each visit type's N
# in the shape legend (the visit type's total N; max() just guards against a
# condition with a smaller N, and here every condition has the same one).
EM_LABELS <- unname(BC_LABELS[BC_BASE_BINARY])   # method A: the five single conditions, table order
fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE)
ratio_a <- ratio_tab |>
  filter(visit %in% PLOT_VISITS, str_detect(scenario, "^Method A"), label %in% EM_LABELS) |>
  mutate(visit = factor(visit, levels = PLOT_VISITS),
         label = factor(label, levels = EM_LABELS)) |>
  group_by(visit) |>
  mutate(visit_lab = paste0(visit, " (N = ", fmt_n(max(n_cases)), ")")) |>
  ungroup() |>
  mutate(visit_lab = factor(visit_lab, levels = unique(visit_lab[order(visit)])))
if (nrow(ratio_a) > 0) {
  # shape for each legend entry from its visit type
  a_shapes <- set_names(
    VISIT_SHAPES[as.character(ratio_a$visit[match(levels(ratio_a$visit_lab), ratio_a$visit_lab)])],
    levels(ratio_a$visit_lab))
  method_a_plot <- ggplot(ratio_a, aes(estimate, label, shape = visit_lab)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6, reverse = TRUE)) +
    scale_shape_manual(values = a_shapes, name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(x = expression("Ratio of PM"[2.5]~"rate ratios per +0.10 in the share of assigned schools with the condition"),
         y = NULL) +
    theme_pub() +
    theme(legend.position = "bottom") +
    rr_log_axis(ticks = seq(0.9, 1.1, by = 0.01), minor = 0.005)
  print(method_a_plot)
  save_plot(method_a_plot, "sensitivity_method_a_ratio_of_rrs", OUT_DIR, width = 7.5, height = 6)
}
