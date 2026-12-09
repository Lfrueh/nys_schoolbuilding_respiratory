#' Exploratory effect modification of the PM2.5 association by building quality
#' (the non-HVAC variables: moisture, ventilation, leaks, air intake hazard).
#' Refits the saved final PM2.5 model with an exposure-by-modifier interaction,
#' two ways: (1) binary modifiers (methods C and D, one assigned school) and
#' (2) continuous modifiers (methods A and B, district-weighted shares), and
#' compares the methods within each.
#' Run after 04_model_building.R (pm25_final_spec.rds) and
#' 01_build_analytic_dataset.R. Needs the encrypted drive mounted.
#' Output: results/exploratory/effect_modification/ (CSV and figures)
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
source(here("R", "00_helper_functions", "visualization.R"))

# Paths ----
LF_PATH <- sparcs_path("lf-dissertation-data")
AIM2_PATH <- file.path(LF_PATH, "analytic_aim2")   # exposures
BCS_PATH <- file.path(LF_PATH, "analytic_bcs")     # building quality by method
SPEC_DIR <- here("results", "analytic", "model_building")
OUT_DIR <- here("results", "exploratory", "effect_modification")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Settings ----
# Non-HVAC variables, the ones meant to modify PM2.5 (indoor air quality):
# 0/1 flags (C, D) or shares (A, B). water_intrusion_any is any leak (classroom,
# other areas, roof or foundation); mold_water_damage is exploratory.
EM_VARS <- c("water_intrusion_any", "mold_water_damage", "moisture_poor",
             "intake_hazard_any", "ventilation_poor_adj")
# The same flags, split into their parts. In the data, but not modelled unless
# added to EM_VARS: leaks_classroom, leaks_other, leaks_roof_active,
# leaks_foundation, intakes_blocked, dampers_not_working, duct_debris,
# intake_debris

# Counts (0-4) of water intrusion issues and of ventilation faults, analysed as
# ordinal: 0, 1 and 2+ (see the hazard counts section). They are not binarized
# like the flags above: C and D keep the count (rounded), A and B the mean count.
COUNT_VARS <- c("count_water_intrusion", "count_ventilation_faults")
ORDINAL_TOP <- 2L   # highest ordinal level: "2+"

# Methods compared within each type of modifier
BINARY_METHODS <- c("D")                  # one assigned school per cell
CONT_METHODS <- c("A")   # share over the district's schools

# C and D are 0/1 except for the ~1% of cells whose school has several
# buildings (then a floor-area share). Those are called "poor" when at least
# this share of the school's area is poor.
BINARY_CUT <- 0.5

# Continuous modifiers are shares in [0, 1]. RR at 0 and at 1 are extremes (few
# cells are near 1), so the headline contrast is the ratio of RRs per +0.10
# (10 percentage points).
CONT_STEP <- 0.1

# Outcomes: all respiratory visits, and asthma only
OUTCOMES <- list(all_respiratory = NULL, asthma = "asthma")

# Same rows for every method of a comparison (rows with a value in all of the
# compared methods), so differences are due to the assignment and not to which
# cells have data
COMMON_ROWS <- TRUE

# Final PM2.5 model (linear x linear, adjusted for temperature, clustered by
# county); the reference and the per-unit contrast come from the saved spec
pm_spec <- load_model_spec("pm25", SPEC_DIR)
PM_FROM <- pm_spec$cen
PM_PER <- pm_spec$per

## ===============================================
#' Data ----
## ===============================================

# Exposures and outcome ----
# School-year months only, as in the main analysis; rows without PM2.5 dropped
expo <- open_dataset(AIM2_PATH) |>
  select(stratum_id, case, ccdate, county_fips, resp_group,
         all_of(pm_spec$lag_cols),
         # unname(): unlist() names the columns after the adjustment ("temp1",
         # ...), and select() would rename the columns to those names
         all_of(unname(unlist(map(pm_spec$adjust, "lag_cols"))))) |>
  collect() |>
  as_tibble() |>   # arrow can return a data.table
  filter(!lubridate::month(ccdate) %in% c(7, 8), !is.na(pm25_lag0))

# Building quality of every method, side by side ----
# Same case and control rows in every method, so they join on stratum and date.
# The modifier of a matched set is the same on all its days, so only the
# interaction (not the modifier alone) is estimated.
get_modifiers <- function(method, vars = c(EM_VARS, COUNT_VARS)) {
  open_dataset(BCS_PATH) |>
    filter(bcs_method == method) |>
    select(stratum_id, ccdate, all_of(vars)) |>
    collect() |>
    as_tibble() |>
    rename_with(\(x) paste0(x, "__", method), all_of(vars))
}

ALL_METHODS <- c(BINARY_METHODS, CONT_METHODS)
dat <- reduce(map(ALL_METHODS, get_modifiers),
              \(x, y) left_join(x, y, by = c("stratum_id", "ccdate")),
              .init = expo)
stopifnot(nrow(dat) == nrow(expo))   # the joins must not add or drop rows

# C and D to 0/1 (see BINARY_CUT); missing stays missing
dat <- dat |>
  mutate(across(
    matches(paste0("__(", paste(BINARY_METHODS, collapse = "|"), ")$")) &
      !starts_with(COUNT_VARS),
    \(x) as.integer(x >= BINARY_CUT)
  ))

## ===============================================
#' Fit one modifier x method ----
## ===============================================

# run_one() ----
# One interaction model and its tidy results. `methods` are all the methods of
# the comparison, used to keep common rows.
run_one <- function(d, var, method, methods, step = NULL, mod_values = c(0, 1)) {
  col <- paste0(var, "__", method)
  if (COMMON_ROWS) {
    all_cols <- paste0(var, "__", methods)
    d <- d[stats::complete.cases(d[all_cols]), ]
  }
  m <- fit_cb_em(d, pm_spec, col)
  em_results(m, PM_FROM, PM_PER, mod_values = mod_values, step = step) |>
    mutate(variable = var, method = method,
           # Share of cases with the modifier at its high value (binary) or its
           # mean (continuous), to see how much information the contrast has
           mod_summary = mean(d[[col]][d$case == 1], na.rm = TRUE),
           .before = 1)
}

# run_group() ----
# All variables x methods of one comparison, for one outcome subset
run_group <- function(d, methods, step = NULL) {
  expand_grid(var = EM_VARS, method = methods) |>
    pmap(\(var, method) {
      message("  ", var, " / ", method)
      tryCatch(
        run_one(d, var, method, methods, step = step),
        error = \(e) {
          message("    FAILED: ", conditionMessage(e))
          NULL
        }
      )
    }) |>
    compact() |>
    list_rbind()
}

## ===============================================
#' Run ----
## ===============================================

# Each fit refits the temperature adjustment on millions of rows, so this takes
# a while: 4 variables x 5 methods x 2 outcomes = 40 fits
results <- imap(OUTCOMES, \(grp, outcome) {
  message("Outcome: ", outcome)
  d <- if (is.null(grp)) dat else filter(dat, resp_group %in% grp)
  bind_rows(
    run_group(d, BINARY_METHODS) |> mutate(type = "binary"),
    run_group(d, CONT_METHODS, step = CONT_STEP) |> mutate(type = "continuous")
  )
}) |>
  list_rbind(names_to = "outcome")

write_csv(results, file.path(OUT_DIR, "pm25_effect_modification.csv"))

## ===============================================
#' Tables ----
## ===============================================

# Interaction: ratio of RRs and its p-value, by variable and method
# Binary: modifier 1 vs 0. Continuous: per +CONT_STEP.
ratio_tab <- results |>
  filter(str_detect(term, "^Ratio"),
         type == "binary" | str_detect(term, "per")) |>
  select(outcome, type, variable, method, estimate, lo, hi, p_interaction,
         n_cases, mod_summary)
print(ratio_tab, n = Inf)
write_csv(ratio_tab, file.path(OUT_DIR, "pm25_em_ratio_of_rrs.csv"))

## ===============================================
#' Figures ----
## ===============================================

# Ratio of RRs by method ----
# One point per method with its 95% CI; the dashed line at 1 = no interaction.
# Methods side by side show how much the assignment type changes the answer.
plot_ratio <- function(tab, xlab, title = NULL, subtitle = NULL) {
  tab |>
    mutate(method = factor(method, levels = ALL_METHODS)) |>
    ggplot(aes(estimate, method, colour = method)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi)) +
    facet_grid(variable ~ outcome) +
    scale_colour_manual(values = pub_colors(length(ALL_METHODS)), guide = "none") +
    scale_y_discrete(limits = rev) +
    labs(x = xlab, y = NULL, title = title, subtitle = subtitle) +
    theme_pub()
}

p_bin <- plot_ratio(
  filter(ratio_tab, type == "binary"),
  xlab = expression("Ratio of PM"[2.5]~"rate ratios, poor vs not poor"),
  subtitle = "Binary modifiers: C = nearest school, D = tuned score"
)
p_cont <- plot_ratio(
  filter(ratio_tab, type == "continuous"),
  xlab = bquote("Ratio of PM"[2.5]~"rate ratios per +"*.(CONT_STEP)*" in the share poor"),
  subtitle = "Continuous modifiers: A = enrollment-weighted, B1 / B2 = enrollment + distance"
)
p_bin
p_cont
save_plot(p_bin, "pm25_em_binary_C_vs_D", OUT_DIR, width = 7, height = 7)
save_plot(p_cont, "pm25_em_continuous_A_vs_B", OUT_DIR, width = 7, height = 7)

# Forest plot: PM2.5 rate ratio by building quality ----
# The headline figure. Rate ratio for a PM_PER increase in PM2.5 where the
# assigned building is fine (modifier = 0) and where it has the problem
# (modifier = 1). A higher RR in the second group = more PM2.5 risk in schools
# with the problem. For the district-weighted methods (A, B1, B2) the modifier
# is the share of assigned schools with the problem, so 0 and 1 are the
# extremes (no school vs all schools).
level_labels <- c(`0` = "No problem (0)", `1` = "Problem (1)")
p_forest <- results |>
  filter(str_detect(term, "^RR at")) |>
  mutate(
    level = factor(level_labels[str_extract(term, "[01]$")], levels = level_labels),
    method = factor(method, levels = ALL_METHODS),
    type = factor(type, levels = c("binary", "continuous"),
                  labels = c("Binary (C, D)", "District share (A, B)"))
  ) |>
  ggplot(aes(estimate, method, colour = level)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6)) +
  # Rows: building variable and method type (free y so each type shows only its
  # own methods); columns: outcome
  facet_grid(variable + type ~ outcome, scales = "free_y", space = "free_y") +
  scale_colour_manual(values = pub_colors(2)) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_text(angle = 0))
p_forest
save_plot(p_forest, "pm25_em_forest", OUT_DIR, width = 8, height = 9)

## ===============================================
#' Respiratory groups separately (methods A and D) ----
## ===============================================

# The forest plot above, repeated for each respiratory group (asthma, URI,
# pneumonia, ...) next to all respiratory visits, with only methods A (district
# share) and D (one tuned school). Same model, same contrast (PM_PER increase,
# modifier 0 vs 1), fitted separately in each group.

# Settings ----
GROUP_METHODS <- c("A", "D")
MIN_CASES_GROUP <- 500   # groups with fewer cases are skipped (unstable slope)

# Groups big enough to fit ----
group_n <- dat |>
  filter(case == 1, !is.na(resp_group)) |>
  count(resp_group) |>
  arrange(desc(n))
print(group_n, n = Inf)
GROUPS <- group_n |> filter(n >= MIN_CASES_GROUP) |> pull(resp_group)

# Run ----
# 4 variables x 2 methods x (all respiratory + each group). run_one() keeps
# only rows with a value in both A and D (COMMON_ROWS), so the two methods are
# compared on the same cells.
group_results <- expand_grid(
  group = c("all respiratory", GROUPS), var = EM_VARS, method = GROUP_METHODS
) |>
  pmap(\(group, var, method) {
    message("  ", group, " / ", var, " / ", method)
    d <- if (group == "all respiratory") dat else filter(dat, resp_group == group)
    tryCatch(
      run_one(d, var, method, GROUP_METHODS,
              step = if (method == "A") CONT_STEP) |>
        mutate(outcome = group),
      error = \(e) {
        message("    FAILED: ", conditionMessage(e))
        NULL
      }
    )
  }) |>
  compact() |>
  list_rbind()

write_csv(group_results, file.path(OUT_DIR, "pm25_em_by_resp_group.csv"))

# Ratio of RRs and p-values, to read next to the figure
group_ratio_tab <- group_results |>
  filter(str_detect(term, "^Ratio"),
         method == "D" | str_detect(term, "per")) |>
  select(outcome, variable, method, estimate, lo, hi, p_interaction, n_cases)
print(group_ratio_tab, n = Inf)
write_csv(group_ratio_tab, file.path(OUT_DIR, "pm25_em_by_resp_group_ratio.csv"))

# Forest plot ----
# Same layout and colors as the plot above (rate ratio per PM_PER without and
# with the problem, one pair per row); the rows are now the outcomes, all
# respiratory first, and the columns are methods A and D. (Ten outcomes in
# columns, as above, would be too wide.) Method A's "problem" is the extreme,
# all assigned schools (share 1) vs none (share 0).
method_labels <- c(A = "A: district share", D = "D: one tuned school")
group_levels <- c("all respiratory", GROUPS)

select_outcomes <- c("all respiratory", "acute_uri", "acute_lri", "influenza", "asthma", "rhinitis")
p_forest_groups <- group_results |>
  filter(outcome %in% select_outcomes) |>
  filter(str_detect(term, "^RR at")) |>
  mutate(
    level = factor(level_labels[str_extract(term, "[01]$")], levels = level_labels),
    outcome = factor(outcome, levels = group_levels),
    method = factor(method_labels[method], levels = method_labels)
  ) |>
  ggplot(aes(estimate, outcome, colour = level)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6)) +
  facet_grid(variable ~ method) +
  scale_colour_manual(values = pub_colors(2)) +
  scale_y_discrete(limits = rev) +
  scale_x_continuous(limits = c(0,2)) +
  labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_text(angle = 0))
p_forest_groups

save_plot(p_forest_groups, "pm25_em_forest_by_resp_group_smaller", OUT_DIR,
          width = 9, height = 11)

## ===============================================
#' Coarser respiratory categories (methods A and D) ----
## ===============================================

# The by-group forest plot above, with the diagnosis groups merged into a few
# broader categories. Fewer, larger groups give tighter intervals than the
# small groups (rhinitis, bronchitis, respiratory failure), and the merged
# categories are closer to a single mechanism for PM2.5 and indoor air quality.
# Same model, contrast and methods as above.

# Settings ----
# The mapping is the one subjective choice here: edit it to regroup. Every
# resp_group not listed is left out (and reported below).
COARSE_GROUPS <- list(
  "Asthma & rhinitis"             = c("asthma", "rhinitis"),
  "Upper respiratory infection"   = "acute_uri",
  # Influenza alone: ~6,000 cases, and epidemic and seasonal, so it behaves
  # differently from the other infections
  "Influenza"                     = "influenza",
  "Lower respiratory infection"   = c("acute_lri", "pneumonia", "bronchitis_nos"),
  "Symptoms & respiratory failure" = c("resp_symptoms", "resp_failure")
)

# Groups left out of every category, so nothing is dropped silently
unassigned <- setdiff(na.omit(unique(dat$resp_group)), unlist(COARSE_GROUPS))
if (length(unassigned) > 0) {
  message("resp_group not in any coarse category: ", paste(unassigned, collapse = ", "))
}

# Run ----
coarse_results <- expand_grid(
  group = c("all respiratory", names(COARSE_GROUPS)), var = EM_VARS,
  method = GROUP_METHODS
) |>
  pmap(\(group, var, method) {
    message("  ", group, " / ", var, " / ", method)
    d <- if (group == "all respiratory") {
      dat
    } else {
      filter(dat, resp_group %in% COARSE_GROUPS[[group]])
    }
    tryCatch(
      run_one(d, var, method, GROUP_METHODS,
              step = if (method == "A") CONT_STEP) |>
        mutate(outcome = group),
      error = \(e) {
        message("    FAILED: ", conditionMessage(e))
        NULL
      }
    )
  }) |>
  compact() |>
  list_rbind()

write_csv(coarse_results, file.path(OUT_DIR, "pm25_em_by_coarse_group.csv"))

coarse_ratio_tab <- coarse_results |>
  filter(str_detect(term, "^Ratio"),
         method == "D" | str_detect(term, "per")) |>
  select(outcome, variable, method, estimate, lo, hi, p_interaction, n_cases)
print(coarse_ratio_tab, n = Inf)
write_csv(coarse_ratio_tab, file.path(OUT_DIR, "pm25_em_by_coarse_group_ratio.csv"))

# Forest plot ----
# Same layout, colors and labels as p_forest_groups
coarse_levels <- c("all respiratory", names(COARSE_GROUPS))
p_forest_coarse <- coarse_results |>
  filter(str_detect(term, "^RR at")) |>
  mutate(
    level = factor(level_labels[str_extract(term, "[01]$")], levels = level_labels),
    outcome = factor(outcome, levels = coarse_levels),
    method = factor(method_labels[method], levels = method_labels)
  ) |>
  ggplot(aes(estimate, outcome, colour = level)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi),
                  position = position_dodge(width = 0.6)) +
  facet_grid(variable ~ method) +
  scale_colour_manual(values = pub_colors(2)) +
  scale_y_discrete(limits = rev) +
  labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
       y = NULL) +
  theme_pub() +
  theme(strip.text.y = element_text(angle = 0))
p_forest_coarse

save_plot(p_forest_coarse, "pm25_em_forest_by_coarse_group", OUT_DIR,
          width = 9, height = 8)

## ===============================================
#' Crowding: enrollment and students per classroom area (methods A and D) ----
## ===============================================

# Does the PM2.5 association differ by school size (total enrollment) or by
# crowding (students per 1,000 classroom square feet)? Both are made in
# 09_create_final_analytic_variables.R from the BCS building survey (summed over
# the school's buildings) and need 01_build_analytic_dataset.R part 2 to have
# been rerun so that analytic_bcs has them. Each is cut into low / mid / high
# thirds and the PM2.5 rate ratio is estimated in each third from one
# interaction model (the "mid" and "high" thirds against "low").

# Settings ----
SIZE_VARS <- c("enrollment", "students_per_1000_sqft")
CAT_METHODS <- c("A", "D")   # as in the by-group plots; any of ALL_METHODS works
# All respiratory visits and the coarser categories (COARSE_GROUPS, above)
CAT_OUTCOMES <- c(list("all respiratory" = NULL), COARSE_GROUPS)

# Data ----
# Same rows as `dat`; the size variables of each method are joined on stratum
# and date. (`dat` is replaced rather than copied, to keep memory down.)
size_mods <- reduce(map(CAT_METHODS, \(m) get_modifiers(m, SIZE_VARS)),
                    \(x, y) full_join(x, y, by = c("stratum_id", "ccdate")))
n_before <- nrow(dat)
dat <- left_join(dat, size_mods, by = c("stratum_id", "ccdate"))
stopifnot(nrow(dat) == n_before)   # the join must not add or drop rows
rm(size_mods)

# Cut into thirds and fit ----
## run_thirds() ----
# For one variable: keep the rows with a value in every method in CAT_METHODS
# (the "schools with that available", the same cells for each method), cut each
# method's value into thirds, and fit the PM2.5 x modifier interaction per
# method and outcome. The cut points are the 1/3 and 2/3 quantiles over the
# cases (one case per matched set, so the modifier is not counted once per
# control day). Returns the results, the cut points and the cases per third.
run_thirds <- function(var, labels) {
  cols <- paste0(var, "__", CAT_METHODS)
  d <- dat[stats::complete.cases(dat[cols]), ]

  cuts <- map(set_names(cols, CAT_METHODS), \(col) {
    stats::quantile(d[[col]][d$case == 1], c(1/3, 2/3), na.rm = TRUE)
  })
  for (method in CAT_METHODS) {
    col <- paste0(var, "__", method)
    d[[paste0(col, "_mid")]] <- as.numeric(d[[col]] > cuts[[method]][1] &
                                             d[[col]] <= cuts[[method]][2])
    d[[paste0(col, "_high")]] <- as.numeric(d[[col]] > cuts[[method]][2])
  }

  fits <- expand_grid(outcome = names(CAT_OUTCOMES), method = CAT_METHODS) |>
    pmap(\(outcome, method) {
      message("  ", var, " / ", outcome, " / ", method)
      grp <- CAT_OUTCOMES[[outcome]]
      dd <- if (is.null(grp)) d else filter(d, resp_group %in% grp)
      col <- paste0(var, "__", method)
      tryCatch({
        m <- fit_cb_em(dd, pm_spec, paste0(col, c("_mid", "_high")))
        em_results_cat(m, PM_FROM, PM_PER, labels) |>
          mutate(outcome = outcome, method = method, variable = var, .before = 1)
      }, error = \(e) {
        message("    FAILED: ", conditionMessage(e))
        NULL
      })
    }) |>
    compact() |>
    list_rbind()

  list(
    results = fits,
    cuts = imap(cuts, \(q, mt) tibble(variable = var, method = mt,
                                      cut_low_mid = q[[1]], cut_mid_high = q[[2]])) |>
      list_rbind(),
    # Cases in each third, to see how balanced the groups are
    n_cases = imap(set_names(cols, CAT_METHODS), \(col, mt) {
      tibble(variable = var, method = mt,
             level = factor(c("low", "mid", "high")[1 + d[[paste0(col, "_mid")]] +
                                2 * d[[paste0(col, "_high")]]],
                            levels = c("low", "mid", "high")),
             case = d$case) |>
        filter(case == 1) |>
        count(variable, method, level)
    }) |>
      list_rbind()
  )
}

## plot_thirds() ----
# Same layout as the forest plots above: PM2.5 rate ratio per PM_PER in each
# third (colors), one pair of rows per method, columns = outcome
plot_thirds <- function(res, labels, title) {
  res |>
    filter(str_detect(term, "^RR at")) |>
    mutate(level = factor(str_remove(term, "^RR at "), levels = labels),
           outcome = factor(outcome, levels = names(CAT_OUTCOMES)),
           method = factor(method, levels = CAT_METHODS)) |>
    ggplot(aes(estimate, method, colour = level)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6)) +
    facet_wrap(~ outcome, labeller = labeller(outcome = label_wrap_gen(22))) +
    scale_colour_manual(values = pub_colors(3)) +
    scale_y_discrete(limits = rev) +
    labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
         y = NULL, title = title) +
    theme_pub()
}

## ===============================================
#' Enrollment ----
## ===============================================

# Enrollment is higher in secondary schools, so the thirds partly separate
# school levels (age is matched within a set, but not across sets).
enroll_labels <- c("Low enrollment", "Mid enrollment", "High enrollment")
enroll <- run_thirds("enrollment", enroll_labels)
print(enroll$cuts)
print(enroll$n_cases)
print(enroll$results |> filter(str_detect(term, "^Ratio")), n = Inf)
write_csv(enroll$results, file.path(OUT_DIR, "pm25_em_enrollment_thirds.csv"))

p_enroll <- plot_thirds(enroll$results, enroll_labels,
                        "PM2.5 association by school enrollment (thirds)")
p_enroll
save_plot(p_enroll, "pm25_em_forest_enrollment", OUT_DIR, width = 10, height = 6)

## ===============================================
#' Crowding ----
## ===============================================

# Students per 1,000 classroom square feet (more students per area = more
# crowded), for the schools with both counts in the building survey.
crowd_labels <- c("Low crowding", "Mid crowding", "High crowding")
crowd <- run_thirds("students_per_1000_sqft", crowd_labels)
print(crowd$cuts)
print(crowd$n_cases)
print(crowd$results |> filter(str_detect(term, "^Ratio")), n = Inf)
write_csv(crowd$results, file.path(OUT_DIR, "pm25_em_crowding_thirds.csv"))

p_crowd <- plot_thirds(crowd$results, crowd_labels,
                       "PM2.5 association by classroom crowding (thirds)")
p_crowd
save_plot(p_crowd, "pm25_em_forest_crowding", OUT_DIR, width = 10, height = 6)

## ===============================================
#' Compounding building problems: counts of hazards (methods C and D) ----
## ===============================================

# Does the PM2.5 association grow with the number of building problems at the
# school, not just with each problem alone? The exposure here is a count of the
# four non-HVAC flags (0/1 each): all four (0-4), the two moisture-related ones
# (moisture, leaks; 0-2) and the two ventilation / air-intake ones (indoor air
# quality; 0-2). A count needs 0/1 flags, so only the single-school methods
# (C and D, binarized at BINARY_CUT) are used; for the district-share methods
# (A, B) a "count" would be an expected count (a sum of shares), left out here.
# Per outcome, method and count: (1) one interaction model with a separate PM2.5
# rate ratio at each count (0 hazards is the reference) and (2) a linear
# version, giving the ratio of rate ratios per additional hazard (a trend test).

# Settings ----
COUNT_METHODS <- BINARY_METHODS   # C, D
COUNT_EXPOSURES <- list(
  total    = c("moisture_poor", "water_intrusion_any", "ventilation_poor_adj", "intake_hazard_any"),
  moisture = c("moisture_poor", "water_intrusion_any"),
  iaq      = c("ventilation_poor_adj", "intake_hazard_any"),
  # Counts that already exist in the data (ordinal 0, 1, 2+)
  water_count = "count_water_intrusion",
  vent_count  = "count_ventilation_faults"
)
COUNT_LABELS <- c(total = "All hazards (0-4)", moisture = "Moisture hazards (0-2)",
                  iaq = "Air quality hazards (0-2)",
                  water_count = "Water intrusion issues (0, 1, 2+)",
                  vent_count = "Ventilation faults (0, 1, 2+)")
# The highest counts are rare. Counts with fewer than this many cases in total
# (all respiratory) are pooled with the next lower one and shown as "k+" (e.g.
# "3+"); one cut for both methods so the levels match. 0 keeps every count.
MIN_CASES_LEVEL <- 500
COUNT_TREND <- TRUE   # also fit the linear (per additional hazard) version
count_method_labels <- c(C = "C: nearest school", D = "D: one tuned school")

# Outcomes: all respiratory visits, and the coarser categories
COUNT_OUTCOMES <- c(list("all respiratory" = NULL), COARSE_GROUPS)
OUT_COUNT <- names(COUNT_OUTCOMES)

# Fit ----
## run_counts() ----
# One count exposure: the rows with every component in every method (the same
# cells for C and D), the count per method, pooled levels, and the models.
run_counts <- function(name, comps) {
  col_of <- \(method) paste0(comps, "__", method)
  d <- dat[stats::complete.cases(dat[unlist(map(COUNT_METHODS, col_of))]), ]
  # A variable that already is a count (water intrusion issues, ventilation
  # faults) is used as it is, rounded (a school with several buildings has a
  # mean count); flags are added up
  precounted <- all(comps %in% COUNT_VARS)
  for (method in COUNT_METHODS) {
    d[[paste0("count__", method)]] <- if (precounted) {
      round(d[[col_of(method)]])
    } else {
      rowSums(d[col_of(method)])
    }
  }

  # Highest count kept as its own level: the highest one reached by at least
  # MIN_CASES_LEVEL cases (at that count or above), the smaller of the methods
  # (for an ordinal count the levels are fixed: 0, 1 and 2+)
  max_count <- if (precounted) 4L else length(comps)
  tops <- map_int(COUNT_METHODS, \(mt) {
    x <- d[[paste0("count__", mt)]][d$case == 1]
    ok <- which(map_int(seq_len(max_count), \(l) sum(x >= l)) >= MIN_CASES_LEVEL)
    max(c(1L, ok))
  })
  top <- if (precounted) ORDINAL_TOP else min(tops)
  labels <- c(as.character(seq_len(top) - 1L),
              if (top < max_count) paste0(top, "+") else as.character(top))
  # Indicators of each level above 0, one set per method
  for (method in COUNT_METHODS) {
    lev <- pmin(d[[paste0("count__", method)]], top)
    for (l in seq_len(top)) d[[paste0("lev", l, "__", method)]] <- as.numeric(lev == l)
  }

  fits <- expand_grid(outcome = names(COUNT_OUTCOMES), method = COUNT_METHODS) |>
    pmap(\(outcome, method) {
      message("  ", name, " / ", outcome, " / ", method)
      grp <- COUNT_OUTCOMES[[outcome]]
      dd <- if (is.null(grp)) d else filter(d, resp_group %in% grp)
      tryCatch({
        m <- fit_cb_em(dd, pm_spec, paste0("lev", seq_len(top), "__", method))
        by_level <- em_results_cat(m, PM_FROM, PM_PER, labels) |>
          mutate(outcome = outcome, method = method, exposure = name, .before = 1)
        trend <- if (COUNT_TREND) {
          mt <- fit_cb_em(dd, pm_spec, paste0("count__", method))
          em_results(mt, PM_FROM, PM_PER, mod_values = c(0, 1)) |>
            filter(str_detect(term, "^Ratio")) |>
            mutate(outcome = outcome, method = method, exposure = name, .before = 1)
        }
        list(by_level = by_level, trend = trend)
      }, error = \(e) {
        message("    FAILED: ", conditionMessage(e))
        NULL
      })
    }) |>
    compact()

  list(
    by_level = list_rbind(map(fits, "by_level")),
    trend = list_rbind(map(fits, "trend")),
    labels = labels,
    # Cases at each count (before pooling) to see how rare the high counts are
    n_cases = imap(set_names(COUNT_METHODS), \(mt, .) {
      d |> filter(case == 1) |>
        count(count = .data[[paste0("count__", mt)]]) |>
        mutate(exposure = name, method = mt, .before = 1)
    }) |>
      list_rbind()
  )
}

count_fits <- imap(COUNT_EXPOSURES, \(comps, name) run_counts(name, comps))

count_levels <- map(count_fits, "by_level") |> list_rbind()
count_trend <- map(count_fits, "trend") |> list_rbind()
count_labels <- map(count_fits, "labels")
print(map(count_fits, "n_cases") |> list_rbind(), n = Inf)
write_csv(count_levels, file.path(OUT_DIR, "pm25_em_hazard_counts.csv"))
write_csv(count_trend, file.path(OUT_DIR, "pm25_em_hazard_counts_trend.csv"))

# Ratio of RRs per additional hazard, to read next to the figures
print(count_trend |>
        select(exposure, outcome, method, estimate, lo, hi, p_trend = p_interaction,
               n_cases), n = Inf)

# Figures ----
## plot_count_levels() ----
# One exposure: rate ratio per PM_PER at each count (colors), rows = outcomes
# (all respiratory first), columns = method; same layout as the by-group plot
plot_count_levels <- function(exposure, outcomes) {
  labs_x <- count_labels[[exposure]]
  count_levels |>
    filter(exposure == !!exposure, str_detect(term, "^RR at"), outcome %in% outcomes) |>
    mutate(level = factor(str_remove(term, "^RR at "), levels = labs_x),
           outcome = factor(outcome, levels = outcomes),
           method = factor(count_method_labels[method], levels = count_method_labels)) |>
    ggplot(aes(estimate, outcome, colour = level)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.7)) +
    facet_wrap(~ method) +
    scale_colour_manual(values = pub_colors(length(labs_x)), name = "Hazards") +
    scale_y_discrete(limits = rev) +
    labs(x = bquote("Rate ratio per"~.(PM_PER)~mu*g/m^3~"increase in"~PM[2.5]),
         y = NULL, title = COUNT_LABELS[[exposure]]) +
    theme_pub()
}

## plot_count_trend() ----
# Ratio of rate ratios per additional hazard, one panel per count exposure
plot_count_trend <- function(outcomes) {
  count_trend |>
    filter(outcome %in% outcomes) |>
    mutate(exposure = factor(COUNT_LABELS[exposure], levels = COUNT_LABELS),
           outcome = factor(outcome, levels = outcomes),
           method = factor(count_method_labels[method], levels = count_method_labels)) |>
    ggplot(aes(estimate, outcome, colour = method)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_pointrange(aes(xmin = lo, xmax = hi),
                    position = position_dodge(width = 0.6)) +
    facet_wrap(~ exposure) +
    scale_colour_manual(values = pub_colors(2), name = NULL) +
    scale_y_discrete(limits = rev) +
    labs(x = bquote("Ratio of PM"[2.5]~"rate ratios per additional hazard"), y = NULL) +
    theme_pub()
}

## ===============================================
#' Hazard counts: figures ----
## ===============================================

# All respiratory first, then the coarser categories
for (ex in names(COUNT_EXPOSURES)) {
  p <- plot_count_levels(ex, OUT_COUNT)
  print(p)
  save_plot(p, paste0("pm25_em_hazard_count_", ex), OUT_DIR, width = 9, height = 5)
}
if (COUNT_TREND) {
  p_count_trend <- plot_count_trend(OUT_COUNT)
  p_count_trend
  save_plot(p_count_trend, "pm25_em_hazard_count_trend", OUT_DIR,
            width = 10, height = 4.5)
}
