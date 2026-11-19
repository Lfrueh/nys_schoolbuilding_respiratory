#' Sandbox: is the inverse-U temperature curve seen for every ICD category?
#' Pulls the non-NYC case/control rows of ALL diagnoses from the CCO dataset
#' (not just respiratory), attaches minimum temperature lags in memory one
#' icd_cat at a time, fits the same temperature model to each category, and
#' overlays the curves. Nothing is written back to the analytic dataset.
#' Needs the encrypted drive; run after 02_create_cco_dataset.R and
#' R/02_assign_exposures/01_create_lagged_exposures.R.
#' Output: results/exploratory/temp_by_icd/temp_by_icd_cat_*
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

LF_PATH <- sparcs_path("lf-dissertation-data")
CCO_PATH <- file.path(LF_PATH, "cco")
TEMP_PATH <- file.path(LF_PATH, "env-exposures", "maxlag_14", "temp_min")
OUT_DIR <- here("results", "exploratory", "temp_by_icd")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Same spec as the all-respiratory curve in sandbox_temp_issues.Rmd
ARGVAR <- list(fun = "ns", df = 4)
ARGLAG <- list(fun = "ns", df = 3)
LAGS <- paste0("temp_min_lag", 0:6)
YD_COLS <- paste0("yd", 1:6)
REF <- 10
AT <- sort(unique(c(seq(-10, 20, by = 0.5), REF, 0, 20)))
YEARS <- 2005:2019

# Categories with fewer cases are skipped (too few for a 4 + 3 df cross-basis).
# Larger ones are subsampled to MAX_STRATA matched sets: each set is
# independent in a case-crossover, so a random sample of sets gives an unbiased
# (just less precise) curve and keeps memory and run time manageable. NULL = no
# subsampling.
MIN_CASES <- 500
MAX_STRATA <- 300000
set.seed(2026)

## ===============================================
#' Categories ----
## ===============================================

cco <- open_dataset(CCO_PATH)

# Cases per non-NYC category (icd_cat is a partition column, so this is cheap)
cat_counts <- cco |>
  filter(nyc == 0, case == 1) |>
  count(icd_cat) |>
  collect() |>
  arrange(desc(n))
print(cat_counts, n = Inf)

CATS <- cat_counts |> filter(!is.na(icd_cat), n >= MIN_CASES) |> pull(icd_cat)

## ===============================================
#' Build and fit one category ----
## ===============================================

# Header 1 ----
## Data for one category ----
# Case and control rows first (small columns only), then the temperature lags
# joined year by year as an Arrow query
get_cat_data <- function(cat) {
  rows <- cco |>
    filter(nyc == 0, icd_cat == cat) |>
    select(stratum_id, case, ccdate, bg_id, year) |>
    collect() |>
    as_tibble() |>
    # Same July-August drop as the main analysis
    filter(!lubridate::month(ccdate) %in% c(9))

  # Random sample of matched sets (all rows of a set stay together)
  if (!is.null(MAX_STRATA)) {
    ids <- unique(rows$stratum_id)
    if (length(ids) > MAX_STRATA) {
      rows <- filter(rows, stratum_id %in% sample(ids, MAX_STRATA))
    }
  }

  purrr::map(YEARS, \(yr) {
    r <- filter(rows, year == yr)
    if (nrow(r) == 0) return(NULL)
    # Keys cast to the types of the CCO columns so the join matches
    expo <- open_dataset(TEMP_PATH) |>
      filter(year == yr) |>
      mutate(bg_id = cast(block_group, string()),
             ccdate = cast(date, date32())) |>
      select(all_of(c("bg_id", "ccdate", LAGS)))
    arrow_table(r) |>
      left_join(expo, by = c("bg_id", "ccdate")) |>
      collect() |>
      as_tibble()
  }) |>
    purrr::list_rbind() |>
    mutate(yday = lubridate::yday(ccdate))
}

## Day-of-year adjustment ----
# Natural spline (6 df): within-month seasonal drift (e.g. the September
# school-opening surge) is what bends the all-respiratory curve
add_yday <- function(d, df = 6) {
  yd <- splines::ns(d$yday, df = df)
  colnames(yd) <- paste0("yd", seq_len(df))
  dplyr::bind_cols(d, tibble::as_tibble(unclass(yd)))
}

## Fit ----
# Returns the overall curve and RRs at 0 and 20 C vs REF
fit_cat <- function(cat) {
  d <- get_cat_data(cat) |> add_yday()
  m <- fit_cb(d, LAGS, ARGVAR, ARGLAG, adjust_cols = YD_COLS)
  out <- list(pred = predict_cb(m, cen = REF, at = AT),
              rr = rr_at(m, cen = REF, at = c(0, 20)),
              n_cases = sum(d$case))
  rm(d, m); gc(verbose = FALSE)  # one category in memory at a time
  out
}

# A failure in one category should not stop the others
# (possibly() hid the reason, so an error that hits every category looked like
# an empty result; this prints it)
safe_fit_cat <- \(cat) {
  tryCatch(fit_cat(cat), error = \(e) {
    message("  FAILED ", cat, ": ", conditionMessage(e))
    NULL
  })
}

## ===============================================
#' Run ----
## ===============================================

fits <- map(set_names(CATS, as.character(CATS)), \(cat) {
  message("Fitting ", cat, " ...")
  safe_fit_cat(cat)
}) |> compact()

# Stop here rather than fail later in the plots if every fit failed
stopifnot("No category was fitted; see the FAILED messages above" = length(fits) > 0)

## ===============================================
#' Overlay and table ----
## ===============================================

# Category names (the CCO only stores the code). icd_categories.rds has one row
# per diagnosis code, so reduce it to one name per icd_cat
cat_names <- readRDS(here("data", "health", "icd_categories.rds")) |>
  distinct(icd_cat, icd_cat_desc) |>
  mutate(label = str_trunc(icd_cat_desc, 38))
name_of <- \(code) cat_names$label[match(code, cat_names$icd_cat)]

curves <- imap(fits, \(f, cat) mutate(cb_overall_df(f$pred), icd_cat = cat)) |>
  list_rbind() |>
  mutate(label = factor(name_of(icd_cat)),
         resp = icd_cat == "1")  # respiratory highlighted as the comparison

# plot_er() has 10 colors, so the overlay is split in two plots of at most 10
# curves: categories 1-9, then 10-18 plus respiratory (1) as a reference. Codes
# are sorted numerically (they are stored as text).
codes <- as.character(sort(as.integer(names(fits))))
groups <- list(a = codes[as.integer(codes) <= 9],
               b = c("1", codes[as.integer(codes) >= 10]))
# Categories skipped for too few cases (or a failed fit) are dropped
groups <- map(groups, \(g) intersect(g, names(fits)))
stopifnot(all(lengths(groups) <= 10))

# No CIs: many overlapping bands are unreadable (see the forest plot for the
# uncertainty at 20 C)
overlay <- \(cats, nm) {
  preds <- map(fits[cats], "pred") |> set_names(name_of(cats))
  p <- plot_er(
    preds, xlab = "Daily minimum temperature (°C)", ci = FALSE,
    title = "Temperature-response by ICD category",
    subtitle = "Reference 10 °C; lags 0-6; day-of-year adjusted; Sept-June; non-NYC"
  ) + guides(colour = guide_legend(ncol = 2)) +
    theme(legend.text = element_text(size = 8))
  save_plot(p, nm, OUT_DIR, width = 9, height = 6)
  p
}
p_cat_a <- overlay(groups$a, "temp_by_icd_cat_1_9")
p_cat_b <- overlay(groups$b, "temp_by_icd_cat_10_18")
p_cat_a
p_cat_b

# Small multiples: one panel per category, respiratory curve in grey behind
# each one for comparison
resp_curve <- filter(curves, resp) |> select(x, rr_resp = rr)
p_facet <- curves |>
  filter(!resp) |>
  left_join(resp_curve, by = "x") |>
  ggplot(aes(x)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_line(aes(y = rr_resp), colour = "grey60") +
  # 95% CI of the category (the respiratory reference stays a plain line)
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#0072B2", alpha = 0.2) +
  geom_line(aes(y = rr), colour = "#0072B2", linewidth = 0.7) +
  facet_wrap(~ label, labeller = label_wrap_gen(30)) +
  scale_y_continuous(limits = c(0.8,1.2)) +
  labs(x = "Daily minimum temperature (°C)", y = "Cumulative rate ratio",
       subtitle = "Blue = category with 95% CI; grey = respiratory") +
  theme_pub() +
  theme(strip.text = element_text(size = 7))
p_facet
save_plot(p_facet, "temp_by_icd_cat_facets", OUT_DIR, width = 10, height = 8)

# RR at 0 and 20 C vs 10 C, with case counts
rr_tab <- imap(fits, \(f, cat) mutate(f$rr, icd_cat = cat, n_cases = f$n_cases)) |>
  list_rbind() |>
  mutate(label = name_of(icd_cat))
print(rr_tab, n = Inf)
write_csv(rr_tab, file.path(OUT_DIR, "temp_by_icd_cat_rr.csv"))

# Warm-end RR: the inverse-U shows as RR < 1 at 20 C
p_forest <- rr_tab |>
  filter(to == 20) |>
  mutate(label = fct_reorder(label, rr)) |>
  ggplot(aes(rr, label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(xmin = lo, xmax = hi)) +
  labs(x = "Rate ratio, 20 °C vs 10 °C", y = NULL) +
  theme_pub()
p_forest
save_plot(p_forest, "temp_by_icd_cat_forest", OUT_DIR, height = 6)
