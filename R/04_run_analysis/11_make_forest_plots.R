#' All forest and lag-response plots, made from the result CSVs of 04_main_effects.R,
#' 05_effect_modification.R and 06_stratified.R (no data from the encrypted drive and
#' no model refits), so a plot can be changed and redrawn in seconds. The analysis
#' scripts only write tables.
#' Run after 04, 05 and 06 (each section only needs its own script's CSVs).
#' Output: the figures go next to each analysis's tables (results/analytic/...)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(tidyverse)
library(here)
library(ggtext)   # element_markdown(): bold group names in axis labels
library(patchwork)  

source(here("R", "00_helper_functions", "visualization.R"))
source(here("R", "00_helper_functions", "building_conditions.R"))

OUT_ME <- here("results", "analytic", "main_effects")
OUT_EM <- here("results", "analytic", "effect_modification")
OUT_ST <- here("results", "analytic", "stratified")
# Formatted, manuscript-ready figures (like results/tables for the Word tables)
OUT_FIG <- here("results", "figures")

# Shared by all plots ----
# PM2.5 contrast of the models (04_main_effects.R: PM_PER)
PM_PER <- 5
xlab_rr <- bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5])
VISIT_NAMES <- c("All visits", "ED visits", "Inpatient")
# Visit type is marked by shape, the same in every plot: circle = all visits,
# square = ED visits, diamond = inpatient
VISIT_SHAPES <- c("All visits" = 16, "ED visits" = 15, "Inpatient" = 18)
fmt_n <- \(n) format(n, big.mark = ",", scientific = FALSE)

# Building conditions (names and order: building_conditions.R). 05 tests all of
# them; 06 only the two combined flags (STRATA_VARS).
EM_VARS <- BC_BINARY
COUNT_VARS <- BC_COUNTS
STRATA_VARS <- BC_STRATA
VAR_LABELS <- BC_LABELS
# Year built is analysed in 05 and 06 (it is in their CSVs) but not plotted here

## ===============================================
#' Imports ----
## ===============================================

main_effects <- read_csv(file.path(OUT_ME, "pm25_main_effects.csv"), show_col_types = FALSE)
lag_effects <- read_csv(file.path(OUT_ME, "pm25_lag_response_by_visit_age.csv"),
                        show_col_types = FALSE)
# Row order of the groups on the axes follows the CSV (the order set in 04)
dx_order <- unique(main_effects$dx_group)
age_order <- unique(main_effects$age_band)

em_rr <- read_csv(file.path(OUT_EM, "pm25_em_rate_ratios.csv"), show_col_types = FALSE)
em_ratio <- read_csv(file.path(OUT_EM, "pm25_em_ratio_of_rrs.csv"), show_col_types = FALSE)

# Locale levels are stored in lower case (city, suburb, ...); title case for the plots
title_locale <- \(d) mutate(d, level = if_else(family == "Locale", str_to_title(level), level))
strat_main <- read_csv(file.path(OUT_ST, "stratified_main_effects.csv"), show_col_types = FALSE) |>
  title_locale()
ratio_tab <- read_csv(file.path(OUT_ST, "stratified_ratio_of_rrs.csv"), show_col_types = FALSE) |>
  title_locale()
# families and strata in the order they were fitted
strata_tab <- distinct(strat_main, family, level)

## ===============================================
#' Main effects (04_main_effects.R) ----
## ===============================================



# x axis for the forest plots: rate ratios on a log scale (a move from 0.5 to 1
# is the same size as 1 to 2), with ticks at round RR values inside the plotted
# range and light vertical gridlines so effect sizes can be read off the plot.
rr_axis <- rr_log_axis()   # visualization.R

# Main effect: all ages, all respiratory
main_plot <- main_effects |>
  filter(dx_group == "All respiratory", age_band == "All ages") |>
  mutate(visit = factor(visit, levels = VISIT_NAMES),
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
save_plot(main_plot, "pm25_main_effects", OUT_ME, width = 6, height = 3.5)

# By diagnosis: one forest plot, diagnosis groups on the axis, visit type by
# shape. The axis label carries each visit type's N.
dx_plot <- main_effects |>
  filter(dx_group != "All respiratory" & visit != "All visits") |>
  mutate(visit = factor(visit, levels = VISIT_NAMES)) |>
  group_by(dx_group) |>
  mutate(dx_lab = paste0("**", dx_group, "**<br>(", paste0(visit, " N = ", fmt_n(n_cases),
                                                  collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(dx_lab = factor(dx_lab, levels = unique(dx_lab[order(match(dx_group, dx_order))]))) |>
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
save_plot(dx_plot, "pm25_main_effects_bydx", OUT_ME, width = 7.5, height = 9)

# By age band: same layout as the diagnosis plot
age_plot <- main_effects |>
  filter(dx_group == "All respiratory", age_band != "All ages", visit != "All visits") |>
  mutate(visit = factor(visit, levels = VISIT_NAMES)) |>
  group_by(age_band) |>
  mutate(age_lab = paste0("**", age_band, "**<br>(", paste0(visit, " N = ", fmt_n(n_cases),
                                                  collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(age_lab = factor(age_lab, levels = unique(age_lab[order(match(age_band, age_order))]))) |>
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
save_plot(age_plot, "pm25_main_effects_byage", OUT_ME, width = 7.5, height = 5.5)

# Lag-response lines: one line per visit type, age band or diagnosis group
# (from the lag-response CSV; plot_lag_df() is in visualization.R). Figures: visit
# types overall, then age bands and diagnosis groups per visit type.
lag_sets <- list(
  by_visit = filter(lag_effects, stratum == "All ages, all respiratory") |>
    mutate(line = visit)
)
for (v in VISIT_NAMES) {
  tag <- str_replace_all(tolower(v), " ", "_")
  lag_sets[[paste0("by_age_", tag)]] <- filter(lag_effects, visit == v,
                                               dx_group == "All respiratory") |>
    mutate(line = age_band)
  lag_sets[[paste0("by_dx_", tag)]] <- filter(lag_effects, visit == v, age_band == "All ages",
                                              dx_group != "All respiratory") |>
    mutate(line = dx_group)
}
for (nm in names(lag_sets)) {
  lab <- distinct(lag_sets[[nm]], label, visit, line)
  # Shapes always mark visit type (square = ED visits, diamond = inpatient). When
  # the lines are the visit types, shapes are per line; otherwise one shape for
  # all lines (colours then mark age band or diagnosis).
  shapes <- if (n_distinct(lab$visit) > 1) set_names(VISIT_SHAPES[lab$visit], lab$line) else VISIT_SHAPES[[lab$visit[1]]]
  d <- lag_sets[[nm]] |>
    mutate(model = factor(line, levels = unique(line)), panel = factor(""))
  lag_plot <- plot_lag_df(d, ylab = xlab_rr, xlab = "Lag (days after exposure)",
                          shapes = shapes) +
    theme(legend.position = "bottom", strip.text = element_blank())
  print(lag_plot)
  save_plot(lag_plot, paste0("pm25_lag_response_", nm), OUT_ME, width = 6.5, height = 5)
}

## ===============================================
#' Effect modification (05_effect_modification.R) ----
## ===============================================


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
                              levels = unique(visit_lab[order(factor(visit, VISIT_NAMES))])))
}

# Shape for each legend entry ("ED visits (N = ...)") from its visit type, so the
# shape legend carries the visit type and its N
legend_shapes <- \(d) set_names(
  VISIT_SHAPES[as.character(d$visit[match(levels(d$visit_lab), d$visit_lab)])],
  levels(d$visit_lab))

# Forest plots show ED visits and inpatient only (All visits is in the tables;
# three visit types made the plots too busy). Visit type is marked by shape,
# matching 04_main_effects.R: square = ED visits, diamond = inpatient.
PLOT_VISITS <- c("ED visits", "Inpatient")

# Colours are colour-blind friendly (Okabe-Ito) and differ between the binary and
# count plots so the two are not confused: absent / present are blue / vermillion;
# counts 0 / 1 / 2+ are grey (reference) / green / reddish purple.
BINARY_COLORS <- c(Absent = "#0072B2", Present = "#D55E00")
COUNT_COLORS <- c("0" = "#999999", "1" = "#009E73", "2+" = "#CC79A7")

# Binary conditions: RR without and with ----
# Two plots: the single conditions (A) and the two combined flags (B)
forest_binary_fn <- function(vars) {
  d <- em_rr |>
    filter(variable %in% vars, visit %in% PLOT_VISITS) |>
    mutate(level = factor(level, levels = c("Absent", "Present")),
           variable = factor(VAR_LABELS[variable], levels = unname(VAR_LABELS[vars])),
           visit = factor(visit, levels = PLOT_VISITS)) |>
    visit_label()   # N goes in the shape legend, not on the axis
  d |>
    ggplot(aes(estimate, visit, colour = level, shape = visit_lab)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                    linewidth = 0.7, position = position_dodge(width = 0.6)) +
    facet_wrap(vars(variable), ncol = 1, scales = "free_y") +
    scale_colour_manual(values = BINARY_COLORS, name = NULL) +
    scale_shape_manual(values = legend_shapes(d), name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(x = xlab_rr, y = NULL) +
    theme_pub() +
    theme(strip.text = element_text(face = "bold", hjust = 0)) +
    rr_log_axis()   # visualization.R
}
forest_specific <- forest_binary_fn(BC_SPECIFIC)
print(forest_specific)
save_plot(forest_specific, "forest_specific_conditions", OUT_EM, width = 6.5, height = 8)
forest_combined <- forest_binary_fn(BC_STRATA)
print(forest_combined)
save_plot(forest_combined, "forest_combined_flags", OUT_EM, width = 6.5, height = 3)

# Ordinal counts: RR at each count ----
forest_ord_d <- em_rr |>
  filter(variable %in% COUNT_VARS, visit %in% PLOT_VISITS) |>
  mutate(level = factor(level, levels = c("0", "1", "2+")),
         variable = factor(VAR_LABELS[variable], levels = unname(VAR_LABELS[COUNT_VARS])),
         visit = factor(visit, levels = PLOT_VISITS)) |>
  visit_label()
forest_ord <- forest_ord_d |>
  ggplot(aes(estimate, visit, colour = level, shape = visit_lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                  linewidth = 0.7, position = position_dodge(width = 0.6)) +
  facet_wrap(vars(variable), ncol = 1, scales = "free_y") +
  scale_colour_manual(values = COUNT_COLORS, name = "Count") +
  scale_shape_manual(values = legend_shapes(forest_ord_d), name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = xlab_rr, y = NULL) +
  theme_pub() +
  theme(strip.text = element_text(face = "bold", hjust = 0))
forest_ord <- forest_ord + rr_log_axis()   # visualization.R
print(forest_ord)
save_plot(forest_ord, "forest_ordinal_counts", OUT_EM, width = 6.5, height = 5)

# Ratio of RRs ----
ratio_d <- em_ratio |>
  # the eight binary conditions and the counts (2+ vs 0)
  filter(variable %in% EM_VARS | level == "2+", visit %in% PLOT_VISITS) |>
  mutate(label = case_when(
           variable %in% COUNT_VARS ~ paste0(VAR_LABELS[variable], ": 2+ vs 0"),
           .default = VAR_LABELS[variable]),
         # rows in the table order (moisture, then ventilation; counts in place)
         label = factor(label, levels = ifelse(BC_ORDER %in% COUNT_VARS,
                                               paste0(VAR_LABELS[BC_ORDER], ": 2+ vs 0"),
                                               unname(VAR_LABELS[BC_ORDER]))),
         visit = factor(visit, levels = VISIT_NAMES)) |>
  visit_label()
# shape for each legend entry ("ED visits (N = ...)") from its visit type
ratio_shapes <- set_names(VISIT_SHAPES[as.character(
  ratio_d$visit[match(levels(ratio_d$visit_lab), ratio_d$visit_lab)])],
  levels(ratio_d$visit_lab))

forest_ratio <- ratio_d |>
  ggplot(aes(estimate, label, shape = visit_lab)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi), size = 0.8,
                  linewidth = 0.7, position = position_dodge(width = 0.6, reverse = TRUE)) +   # ED visits on top, as in A and B
#  scale_colour_manual(values = pub_colors(length(PLOT_VISITS)), name = NULL) +
  scale_shape_manual(values = ratio_shapes, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = expression("Ratio of PM"[2.5]~"rate ratios"),
       y = NULL) +
  theme_pub()
forest_ratio <- forest_ratio + rr_log_axis()   # visualization.R
print(forest_ratio)
save_plot(forest_ratio, "forest_ratio_of_rrs", OUT_EM, width = 7, height = 6.5)

# Figure 1: effect modification, combined ----
# Left: A single conditions, B the two combined flags, C ordinal counts (a look for a
# dose-response). Right: D ratios of rate ratios for the eight binary conditions and the two counts (2+ vs 0), with
# the legend. The legend is drawn by hand as its own panel under D (a small ggplot of
# keys and text, so entries are left-aligned and cannot overlap): visit-type shapes with
# N, then absent / present, then the count colours. No border. The plots themselves
# have no legend.
# Heights on the left follow the number of panels (6, 2 and 2).
# Entries follow the top-to-bottom order of the points in the plots (ED visits above
# Inpatient, Present above Absent, 2+ above 0; the y axes are reversed). `y` runs from the top entry down.
leg_keys <- tibble(
  y = c(10, 9, 7, 6, 4, 3, 2),
  label = c(levels(ratio_d$visit_lab), "Present", "Absent", "2+", "1", "0"),
  shape = c(unname(ratio_shapes), rep(16, 5)),
  colour = c(rep("black", 2), rev(BINARY_COLORS), rev(COUNT_COLORS)))
legend_panel <- ggplot(leg_keys) +
  # short line through each marker, like the keys of a normal legend
  geom_segment(aes(x = -0.4, xend = 0.4, y = y, yend = y, colour = colour)) +
  geom_point(aes(0, y, shape = shape, colour = colour), size = 3) +
  geom_text(aes(0.8, y, label = label), hjust = 0, size = 3.9) +
  scale_colour_identity() +
  scale_shape_identity() +
  scale_x_continuous(limits = c(-0.6, 7), expand = c(0, 0)) +
  scale_y_continuous(limits = c(1.5, 10.5), expand = c(0, 0)) +
  theme_void()

no_leg <- theme(legend.position = "none")
fig_left <- (forest_specific + no_leg + labs(tag = "A")) /
  (forest_combined + no_leg + labs(tag = "B")) /
  (forest_ord + no_leg + labs(tag = "C")) +
  plot_layout(heights = c(6, 2, 2))
fig_right <- (forest_ratio + no_leg + labs(tag = "D")) / legend_panel +
  plot_layout(heights = c(4, 1))
fig1 <- (fig_left | fig_right) +
  plot_layout(widths = c(1.2, 1))
print(fig1)
save_plot(fig1, "figure1_effect_modification", OUT_FIG, width = 8, height = 12,
          formats = c("png", "pdf"))

#' Stratified analyses (06_stratified.R) ----

# Main effect by stratum ----
level_order <- strata_tab$level |> unique()
fam_of <- \(x) factor(x, levels = unique(strata_tab$family))

# Facet titles go above their panels (facet_wrap), and panel heights follow the
# number of strata in each family, so rows are evenly spaced across panels
# (ggh4x::force_panelsizes). The log RR axis and faint gridlines are from
# rr_log_axis() (visualization.R), as in the main effects plots.
fam_all <- strata_tab$family
fam_sizes <- map_int(unique(fam_all), \(f) sum(fam_all == f))   # strata per family
panel_rows <- ggh4x::force_panelsizes(rows = unit(fam_sizes, "null"))

# Axis label: stratum in bold, then each visit type's number of cases on its own
# line. (Diagnosis and all-visits strata are left out here: diagnosis is in
# 04_main_effects.R.) Needs element_markdown() on the axis.
main_d <- strat_main |>
  filter(visit != "All visits", family != "Diagnosis") |>
  mutate(level = factor(level, levels = level_order), family = fam_of(family),
         visit = factor(visit, levels = VISIT_NAMES)) |>
  group_by(family, level) |>
  mutate(level_lab = paste0("**", level, "**<br>(",
                            paste0(visit, " N = ", fmt_n(n_cases), collapse = "<br>"), ")")) |>
  ungroup() |>
  mutate(level_lab = factor(level_lab, levels = unique(level_lab[order(level)])),
         family = droplevels(family))
# panel heights follow the strata per family in the plotted data
panel_rows_main <- ggh4x::force_panelsizes(
  rows = unit(as.numeric(table(distinct(main_d, family, level)$family)), "null"))

main_plot <- main_d |>
  ggplot(aes(rr, level_lab, shape = visit)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  # reverse = TRUE: points stack in the same order as the N lines in the label
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6, reverse = TRUE)) +
  facet_wrap(vars(family), ncol = 1, scales = "free_y") +
  panel_rows_main +
  scale_shape_manual(values = VISIT_SHAPES, name = NULL) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(axis.text.y = element_markdown(colour = "black"), legend.position = "bottom") +
  rr_log_axis()
print(main_plot)
save_plot(main_plot, "stratified_main_effects", OUT_ST, width = 7.5, height = 11)

# Ratio of RRs: one figure per stratification factor x visit type ----
# Colours mark the building condition. They are colour-blind friendly (Okabe-Ito)
# and avoid the blue and vermillion that mean absent / present in the main
# effect modification plots. The shape is the figure's visit type.
# The two combined flags only (06 tests no other condition).
COND_COLORS <- set_names(c("#E69F00", "#009E73"), unname(VAR_LABELS[STRATA_VARS]))

# One plot for a stratification factor and visit type (no title, so it can go in a patchwork)
# shape_legend = TRUE maps shape to visit type (ED visits / hospitalizations, both always
# listed) so a patchwork can collect a single shape legend next to the colour legend.
strat_ratio_plot <- function(fam, v, x_lab = expression("Ratio of PM"[2.5]~"rate ratios"),
                             shape_legend = FALSE, omit = character(), dodge = 0.7) {
  # `omit`: strata left off the plot (they stay in the CSVs)
  d <- ratio_tab |>
    filter(family == fam, visit == v, variable %in% STRATA_VARS, !level %in% omit) |>
    group_by(level) |>
    # N: the stratum's cases (the largest across conditions, since a few
    # conditions are missing for some cases)
    mutate(level_lab = paste0("**", level, "**<br>(N = ", fmt_n(max(n_cases)), ")")) |>
    ungroup() |>
    mutate(level_lab = factor(level_lab, levels = unique(level_lab[order(factor(level, level_order))])),
           label = factor(label, levels = names(COND_COLORS)))
  ggplot(d, aes(estimate, level_lab, colour = label, shape = visit)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = dodge, reverse = TRUE)) +
    scale_colour_manual(values = COND_COLORS, name = NULL) +
    scale_shape_manual(values = VISIT_SHAPES, name = NULL, limits = PLOT_VISITS,
                       labels = c("ED visits", "Hospitalizations"), drop = FALSE,
                       na.value = VISIT_SHAPES[[v]],
                       guide = if (shape_legend) guide_legend(nrow = 1) else "none") +
    scale_y_discrete(limits = rev) +
    labs(x = x_lab, y = NULL) +
    theme_pub() +
    theme(legend.position = "bottom", axis.text.y = element_markdown(colour = "black")) +
    # colour keys are plain circles; the shapes are in their own legend
    guides(colour = guide_legend(nrow = 1, override.aes = list(shape = 16))) +
    rr_log_axis()
}

# Individual plots: one per factor x visit type
walk(unique(strata_tab$family), \(fam) {
  walk(VISIT_NAMES, \(v) {
    p <- strat_ratio_plot(fam, v,
                          x_lab = expression("Ratio of PM"[2.5]~"rate ratios (present vs absent)")) +
      labs(title = fam, subtitle = v)
    print(p)
    # taller with more strata, since two conditions are dodged within each
    save_plot(p, paste0("stratified_ratio_", str_replace_all(tolower(fam), "[^a-z]+", "_"),
                        "_", str_replace_all(tolower(v), "[^a-z]+", "_")),
              OUT_ST, width = 7, height = 2 + 0.8 * nrow(distinct(filter(strata_tab, family == fam), level)))
  })
})

# Figures 2 and supplementary: ED visits (left) | hospitalizations (right) ----
# Same conditions and colours in both halves, so one shared legend sits at the bottom.
# Figure 2 is by diagnosis; the supplementary figures are by age / school level,
# locale and district child poverty. Heights follow the number of strata.
# The legend is hand-drawn as its own panel (as in Figure 1) so there is exactly one
# shape legend (ED visits / hospitalizations) and one colour legend (building
# condition), left-aligned in a row under both plots.
cond_keys <- tibble(
  label = names(COND_COLORS), colour = unname(COND_COLORS),
  # one column of 2, next to the shape legend
  x = c(3.5, 3.5), y = c(2, 1))
shape_keys <- tibble(label = c("ED visits", "Hospitalizations"),
                     shape = unname(VISIT_SHAPES[PLOT_VISITS]),
                     x = 0, y = c(2, 1))
strat_legend <- ggplot() +
  geom_segment(data = cond_keys, aes(x = x - 0.3, xend = x + 0.3, y = y, yend = y, colour = colour)) +
  geom_point(data = cond_keys, aes(x, y, colour = colour), shape = 16, size = 3) +
  geom_text(data = cond_keys, aes(x + 0.5, y, label = label), hjust = 0, size = 3.9) +
  geom_segment(data = shape_keys, aes(x = x - 0.3, xend = x + 0.3, y = y, yend = y)) +
  geom_point(data = shape_keys, aes(x, y, shape = shape), size = 3) +
  geom_text(data = shape_keys, aes(x + 0.5, y, label = label), hjust = 0, size = 3.9) +
  scale_colour_identity() + scale_shape_identity() +
  scale_x_continuous(limits = c(-0.5, 14), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 2.5), expand = c(0, 0)) +
  theme_void()

# omit_inpatient: strata left off the hospitalization panel (too few cases). Figure 2
# omits respiratory symptoms (N = 274 hospitalizations); the CSVs keep it.
strat_fig <- function(fam, name, width = 11, omit_inpatient = character(), dodge = 0.7) {
  n_lv <- nrow(distinct(filter(strata_tab, family == fam), level))
  no_leg <- theme(legend.position = "none", plot.title = element_text(face = "bold"))
  plots <- (strat_ratio_plot(fam, "ED visits", dodge = dodge) + labs(title = "ED visits", tag = "A") + no_leg |
              strat_ratio_plot(fam, "Inpatient", omit = omit_inpatient, dodge = dodge) +
              labs(title = "Hospitalizations", tag = "B") + no_leg)
  fig <- plots / strat_legend + plot_layout(heights = c(1, 0.12 + 0.02 * (5 - n_lv)))
  if (length(omit_inpatient)) {
    fig <- fig + plot_annotation(
      caption = paste0(paste(omit_inpatient, collapse = ", "),
                       " not shown for hospitalizations (too few cases)."),
      theme = theme(plot.caption = element_text(hjust = 0, size = 9)))
  }
  print(fig)
  save_plot(fig, name, OUT_FIG, width = width, height = 2.5 + 0.9 * n_lv,
            formats = c("png", "pdf"))
}
strat_fig("Diagnosis", "figure2_ratio_by_diagnosis",
          omit_inpatient = "Respiratory symptoms", dodge = 0.45)
strat_fig("Age / school level", "supp_figure_ratio_by_age")
strat_fig("Locale", "supp_figure_ratio_by_locale")
strat_fig("District child poverty", "supp_figure_ratio_by_poverty")
