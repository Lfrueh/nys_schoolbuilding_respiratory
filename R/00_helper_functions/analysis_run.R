#' Shared helpers of the final analysis scripts (main effects, effect
#' modification, stratified and sensitivity analyses): split the data by
#' visit type (ED visits vs inpatient), and fit the saved PM2.5 model with
#' and without a building-quality interaction. Every analysis block calls these
#' with different data, methods, filters or outcomes, so a sensitivity analysis
#' changes an argument and not the model.
#' Needs effect_modification.R and model_building.R sourced first.
#' Everything is namespaced (no library() calls).
#' ================================================

## ===============================================
#' Settings shared by the analysis scripts ----
## ===============================================

# Visit types. `inpt` is 1 for an inpatient stay and 0 for an ED visit (treat and
# release). NA = both together (the reference row of every table).
VISIT_TYPES <- c("All visits" = NA_integer_, "ED visits" = 0L,
                 "Inpatient" = 1L)

# Age bands follow school level (grade = age - 5): elementary grades K-5,
# middle 6-8, high 9-12. Defined once so every analysis, table and the case-
# crossover's age_cat (02_create_cco_dataset.R) use the same cut points.
AGE_BANDS <- list("Elementary (5-10)" = 5:10, "Middle (11-13)" = 11:13,
                  "High (14-17)" = 14:17)

# Failed models ----
# The grid runners below carry on when one model fails (so hours of other fits are
# not lost) and record it here. A script calls stop_if_failures() after saving its
# results, so a failure can never pass unnoticed and leave a model out of a table
# or out of the multiplicity adjustment.
.fit_failures <- new.env()
.fit_failures$log <- character()

record_failure <- function(label, msg) {
  .fit_failures$log <- c(.fit_failures$log, paste0(label, ": ", msg))
  invisible(NULL)
}

stop_if_failures <- function() {
  failed <- .fit_failures$log
  .fit_failures$log <- character()
  if (length(failed)) {
    stop(length(failed), " model(s) failed (results of the others were saved):\n  ",
         paste(failed, collapse = "\n  "), call. = FALSE)
  }
  invisible(TRUE)
}

# filter_visit() ----
# Keeps one visit type. `inpt` is the same on every day of a matched set (case
# and its controls), so the split never breaks a set.
filter_visit <- function(data, visit) {
  code <- VISIT_TYPES[[visit]]
  if (is.na(code)) data else dplyr::filter(data, .data$inpt == code)
}

## ===============================================
#' Say what model is being fitted ----
## ===============================================

# print_model_spec() ----
# Prints the saved specification in plain words so each script's output shows
# the model it ran. `interaction = TRUE` adds the effect modification terms.
print_model_spec <- function(spec, interaction = FALSE) {
  basis <- \(b) paste0(b$fun, if (length(b) > 1) {
    paste0("(", paste(names(b)[-1], unlist(b[-1]), sep = " = ", collapse = ", "), ")")
  })
  adj <- purrr::imap_chr(spec$adjust, \(a, nm) {
    paste0(nm, ": ", length(a$lag_cols), " lags (", a$lag_cols[1], " to ",
           utils::tail(a$lag_cols, 1), "), exposure-response ", basis(a$argvar),
           " x lag-response ", basis(a$arglag))
  })
  cat("MODEL (spec '", spec$name, "', saved ", format(spec$created), ")\n", sep = "")
  cat("  Design:      time-stratified case-crossover; conditional logistic\n",
      "               regression (survival::clogit, Efron ties), strata = matched set\n", sep = "")
  cat("  Exposure:    ", spec$lag_cols[1], " to ", utils::tail(spec$lag_cols, 1),
      " as a distributed lag cross-basis (dlnm)\n", sep = "")
  cat("               exposure-response ", basis(spec$argvar), ", lag-response ",
      basis(spec$arglag), "\n", sep = "")
  cat("  Adjusted:    ", if (length(adj)) paste(adj, collapse = "\n               ")
      else "nothing", "\n", sep = "")
  cat("  Variance:    robust, clustered by ", spec$cluster %||% "(none)", "\n", sep = "")
  cat("  Reported:    rate ratio for +", spec$per, " from a reference of ", spec$cen,
      ", cumulative over lags (and at each lag)\n", sep = "")
  if (interaction) {
    cat("  Interaction: every cross-basis term x the building condition (no main\n",
        "               effect of the condition: constant within a matched set, so\n",
        "               absorbed by the strata). Reports the rate ratio with and\n",
        "               without the condition, their ratio, and a joint Wald p.\n", sep = "")
  }
  if (!is.null(spec$notes)) cat("  Notes:       ", spec$notes, "\n", sep = "")
  invisible(spec)
}

## ===============================================
#' Main effect ----
## ===============================================

# fit_main_pm() ----
# PM2.5 rate ratio per spec$per from the saved final spec (temperature-adjusted,
# clustered by county) on `data`.
fit_main_pm <- function(data, spec) {
  m <- fit_from_spec(data, spec)
  rr_per(m, spec$cen, spec$per) |>
    dplyr::mutate(n_cases = m$fit$nevent, n_rows = m$fit$n,
                  n_clusters = m$n_clusters %||% NA_integer_, .before = 1)
}

## ===============================================
#' Effect modification ----
## ===============================================

# run_em() ----
# One interaction model (binary or share modifier) and its tidy results.
# `methods`: all methods of the comparison, so every method uses the same rows
# (`common_rows`). `step`: ratio of RRs per this increase, for shares.
run_em <- function(data, spec, var, method, methods = method, step = NULL,
                   common_rows = TRUE) {
  col <- paste0(var, "__", method)
  if (common_rows) {
    data <- data[stats::complete.cases(data[paste0(var, "__", methods)]), ]
  }
  m <- fit_cb_em(data, spec, col)
  em_results(m, spec$cen, spec$per, mod_values = c(0, 1), step = step) |>
    dplyr::mutate(
      variable = var, method = method,
      # Share of cases with the modifier at 1 (binary) or its mean (share):
      # a guide to how much information the contrast has
      mod_summary = mean(data[[col]][data$case == 1], na.rm = TRUE),
      .before = 1
    )
}

# run_em_ord() ----
# Ordinal count (0, 1, ..., top+) as indicator interactions; the count is
# rounded first (a school with several buildings has a mean count).
# With `labels` the variable is a category already coded 0, 1, ... (reference
# first), such as the year built group: no rounding, and the level names come
# from `labels`.
run_em_ord <- function(data, spec, var, method, methods = method, top = 2L,
                       common_rows = TRUE, labels = NULL) {
  col <- paste0(var, "__", method)
  if (common_rows) {
    data <- data[stats::complete.cases(data[paste0(var, "__", methods)]), ]
  }
  if (is.null(labels)) {
    lev <- pmin(round(data[[col]]), top)
    labels <- c(as.character(seq_len(top) - 1L), paste0(top, "+"))
  } else {
    lev <- data[[col]]
    top <- length(labels) - 1L
  }
  for (l in seq_len(top)) data[[paste0("lev", l)]] <- as.numeric(lev == l)
  m <- fit_cb_em(data, spec, paste0("lev", seq_len(top)))
  em_results_cat(m, spec$cen, spec$per, labels) |>
    dplyr::mutate(variable = var, method = method, .before = 1)
}

# run_em_grid() ----
# Every visit type x outcome x variable for one method. A failure in one model
# is reported and does not stop the others.
#   outcomes: named list of resp_group values (NULL = all respiratory)
#   count_vars: also fitted as ordinal counts (NULL = none)
#   cat_vars: also fitted as categories; a named list, variable = level labels
#     (reference first), e.g. list(year_built_cat = c("Before 1950", "1950-1979"))
run_em_grid <- function(data, spec, vars, method, visits = names(VISIT_TYPES),
                        outcomes = list(all_respiratory = NULL),
                        count_vars = NULL, step = NULL, top = 2L,
                        cat_vars = NULL) {
  tryfit <- function(expr, label) {
    message("  ", label)
    tryCatch(expr, error = \(e) {
      message("    FAILED: ", conditionMessage(e))
      record_failure(label, conditionMessage(e))
      NULL
    })
  }
  tidyr::expand_grid(visit = visits, outcome = names(outcomes)) |>
    purrr::pmap(\(visit, outcome) {
      grp <- outcomes[[outcome]]
      d <- filter_visit(data, visit)
      if (!is.null(grp)) d <- dplyr::filter(d, resp_group %in% grp)
      bin <- purrr::map(vars, \(v) {
        tryfit(run_em(d, spec, v, method, step = step),
               paste(visit, outcome, v, method, sep = " / "))
      })
      ord <- purrr::map(count_vars, \(v) {
        tryfit(run_em_ord(d, spec, v, method, top = top),
               paste(visit, outcome, v, "(ordinal)", method, sep = " / "))
      })
      cat <- purrr::imap(cat_vars, \(labs, v) {
        tryfit(run_em_ord(d, spec, v, method, labels = labs),
               paste(visit, outcome, v, "(categories)", method, sep = " / "))
      })
      c(bin, ord, unname(cat)) |>
        purrr::compact() |>
        purrr::list_rbind() |>
        dplyr::mutate(visit = visit, outcome = outcome, .before = 1)
    }) |>
    purrr::list_rbind()
}

# run_main_grid() ----
# PM2.5 main effect for every visit type on `data` (rows already filtered).
run_main_grid <- function(data, spec, visits = names(VISIT_TYPES)) {
  purrr::map(visits, \(visit) {
    tryCatch(
      fit_main_pm(filter_visit(data, visit), spec) |>
        dplyr::mutate(visit = visit, .before = 1),
      error = \(e) {
        message("    FAILED main effect (", visit, "): ", conditionMessage(e))
        record_failure(paste("main effect /", visit), conditionMessage(e))
        NULL
      }
    )
  }) |>
    purrr::compact() |>
    purrr::list_rbind()
}

# run_em_strata() ----
# Main effect and effect modification inside each stratum. `strata` is a list of
# list(family = , level = , keep = function(data) subset): `keep` makes the
# stratum's rows (a diagnosis group, an age band, a locale, ...). Every visit
# type is fitted inside every stratum. Returns list(main, em), each with
# `family` and `level` columns.
run_em_strata <- function(data, spec, strata, vars, method,
                          visits = names(VISIT_TYPES), count_vars = NULL,
                          step = NULL, top = 2L, cat_vars = NULL) {
  res <- purrr::map(strata, \(st) {
    message("Stratum: ", st$family, " = ", st$level)
    d <- st$keep(data)
    tag <- \(x) dplyr::mutate(x, family = st$family, level = st$level, .before = 1)
    list(
      main = tag(run_main_grid(d, spec, visits)),
      # `d` is already restricted to the stratum, so the grid's "outcome" label
      # is the stratum name (not the default "all_respiratory")
      em = tag(run_em_grid(d, spec, vars, method, visits = visits,
                           outcomes = stats::setNames(list(NULL), st$level),
                           count_vars = count_vars, step = step, top = top,
                           cat_vars = cat_vars))
    )
  })
  list(main = purrr::list_rbind(purrr::map(res, "main")),
       em = purrr::list_rbind(purrr::map(res, "em")))
}

## ===============================================
#' Formatting ----
## ===============================================

# fmt_rr() ----
# "1.02 (1.01, 1.04)" for tables.
fmt_rr <- function(est, lo, hi, digits = 2) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"), est, lo, hi)
}

# fmt_p() ----
fmt_p <- function(p) {
  dplyr::if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
}

# tidy_ratio() ----
# One ratio of RRs per model, for tables and forest plots: binary modifiers
# present vs absent; shares per `step`; ordinal counts "top+ vs 0". `labels`
# names the variables. `group_cols` are carried along (visit, outcome, ...).
# `cat_ref` names the reference level of each categorical variable (variable =
# label); those give one ratio per other level vs the reference.
tidy_ratio <- function(res, labels, group_cols = c("visit"), cat_ref = NULL) {
  res |>
    dplyr::filter(
      stringr::str_detect(.data$term, "^Ratio"),
      # ordinal: highest level against 0; share methods: the per-step ratio;
      # binary: the 1 vs 0 ratio
      dplyr::case_when(
        .data$variable %in% names(cat_ref) ~
          endsWith(.data$term, paste0(" vs ", cat_ref[.data$variable])),
        stringr::str_detect(.data$variable, "^count_") ~
          stringr::str_detect(.data$term, "\\+ vs 0$"),
        .data$method == "A" ~ stringr::str_detect(.data$term, "per"),
        TRUE ~ stringr::str_detect(.data$term, "modifier 1 vs 0")
      )
    ) |>
    dplyr::mutate(
      label = dplyr::case_when(
        .data$variable %in% names(cat_ref) ~
          paste0(labels[.data$variable], ": ",
                 stringr::str_remove(.data$term, "^Ratio of RRs, ")),
        stringr::str_detect(.data$variable, "^count_") ~
          paste0(labels[.data$variable], ": ",
                 stringr::str_extract(.data$term, "\\S+(?= vs 0)"), " vs 0"),
        .default = unname(labels[.data$variable])
      )
    ) |>
    dplyr::select(dplyr::all_of(group_cols), dplyr::any_of(c("outcome", "method")),
                  variable, label, estimate, lo, hi, p_interaction,
                  dplyr::any_of("p_joint"), n_cases, dplyr::any_of("n_clusters"))
}
