#' Helpers for the main-effects model building (04_model_building.R): fit
#' distributed lag models in a case-crossover design (conditional logistic
#' regression), compare exposure-response / lag-response shapes, search for
#' knots, and save / reload the final model specification.
#' Everything is namespaced (no library() calls). Plot helpers are in
#' visualization.R.
#' ================================================

## ===============================================
#' Fit and compare models ----
## ===============================================

# fit_cb() ----
# One conditional logistic model with a distributed lag cross-basis for the
# exposure, plus optional adjustment terms. Only the columns the model needs
# are carried into the model data, so trying many specifications does not copy
# the exposure columns each time.
#   adjust:      named list of further cross-bases (e.g. temperature), each
#                list(lag_cols = , argvar = , arglag = )
#   adjust_cols: plain columns added as they are (e.g. "temp_min_lag0")
#   cluster:     name of a column; if given, SEs are robust to correlation
#                within its groups (e.g. "county_fips"). Estimates don't change.
# Rows missing any column the model uses are dropped, so adjusted and
# unadjusted fits can be compared on the same rows through fit_cb_grid().
fit_cb <- function(data, lag_cols, argvar, arglag, adjust = NULL,
                   adjust_cols = NULL, cluster = NULL) {
  needed <- unique(c(lag_cols, unlist(purrr::map(adjust, "lag_cols")),
                     adjust_cols, cluster))
  # as_tibble(): the indexing below is data.frame style; a data.table (which
  # arrow can restore from the saved metadata) would read data[needed] as a join
  data <- tibble::as_tibble(data)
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
  adj_terms <- if (length(adjust)) paste0("adj_", names(adjust))
  cluster_term <- if (!is.null(cluster)) paste0("cluster(", cluster, ")")
  f <- stats::reformulate(
    c("cb", adj_terms, adjust_cols, "strata(stratum_id)", cluster_term),
    response = "case"
  )
  # "efron" because clogit's default ("exact") does not allow cluster(). With
  # one case per stratum there are no tied events, so the coefficients are the
  # same as "exact".
  # n_clusters: groups the robust variance rests on (e.g. counties in the model
  # rows). Few clusters make robust SEs and Wald tests too optimistic.
  list(cb = cb, fit = survival::clogit(f, data = d, method = "efron"),
       n_clusters = if (!is.null(cluster)) dplyr::n_distinct(d[[cluster]]))
}

# fit_cb_grid() ----
# Every combination of exposure-response (var_specs) and lag-response
# (lag_specs). Only the fit statistics are kept (the best model is refit with
# fit_cb()), and all models use the same rows, so AIC / BIC are comparable.
# adjust / adjust_cols as in fit_cb(); n_coef then includes the adjustment
# terms (the same in every model).
fit_cb_grid <- function(data, lag_cols, var_specs, lag_specs,
                        adjust = NULL, adjust_cols = NULL) {
  needed <- unique(c(lag_cols, unlist(purrr::map(adjust, "lag_cols")), adjust_cols))
  data <- tibble::as_tibble(data)   # see fit_cb()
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

# predict_cb() ----
# Exposure-response / lag-response predictions from a fit_cb() result.
# coef / vcov are passed directly (rather than the model) because the
# cross-basis is stored under the name "cb" inside the model; model.link
# "log" makes crosspred() return rate ratios. Only the exposure's own
# coefficients are used (they come first); adjustment terms are left out.
# vcov() returns the robust variance when the model was fit with a cluster.
predict_cb <- function(m, cen, at = NULL, from = NULL, to = NULL, ...) {
  i <- seq_len(ncol(m$cb))
  dlnm::crosspred(m$cb, coef = stats::coef(m$fit)[i],
                  vcov = stats::vcov(m$fit)[i, i, drop = FALSE],
                  model.link = "log", cen = cen, at = at, from = from, to = to, ...)
}

## ===============================================
#' Rate ratios from a fitted model ----
## ===============================================

# rr_at() ----
# Cumulative (over all lags) rate ratio at each exposure value in `at`,
# compared with the reference value `cen`.
rr_at <- function(m, cen, at) {
  p <- predict_cb(m, cen = cen, at = at)
  tibble::tibble(from = cen, to = p$predvar, rr = p$allRRfit,
                 lo = p$allRRlow, hi = p$allRRhigh)
}

# rr_per() ----
# Rate ratio for an increase of `per` units from `from`. Centering on `from`
# and predicting at from + per gives exactly `per` units; reading a curve
# predicted from another reference (e.g. at 11.1 vs 6) does not. For a linear
# exposure-response this is the slope per `per` units; for a curved one it is
# only the contrast between those two points.
rr_per <- function(m, from, per = 5) rr_at(m, cen = from, at = from + per)

# rr_compare() ----
# rr_per() for a named list of fit_cb() results, stacked with a `model` column
# and the fit statistics of each model. AIC / BIC are only comparable between
# models fit to the same rows (n_rows); they do not change with clustering,
# which only changes the CIs.
rr_compare <- function(models, from, per = 5) {
  purrr::imap(models, \(m, nm) {
    rr_per(m, from, per) |>
      dplyr::mutate(
        model = nm, n_coef = length(stats::coef(m$fit)),
        AIC = stats::AIC(m$fit), BIC = stats::BIC(m$fit),
        n_rows = m$fit$n, .before = 1
      )
  }) |>
    purrr::list_rbind() |>
    dplyr::relocate(model, from, to, rr, lo, hi)
}

# segment_rr() ----
# RR per `per` units within each section of a piecewise linear fit, from the
# cumulative curve. `breaks` = lower limit, the knots, upper limit. Each
# section's RR and CI come from crosspred() centered at the section's lower
# end, then rescaled to `per` units (exact, because the curve is a straight
# line on the log scale within a section).
segment_rr <- function(m, breaks, per = 5) {
  purrr::map2(head(breaks, -1), tail(breaks, -1), \(a, b) {
    p <- predict_cb(m, cen = a, at = b)
    tibble::tibble(from = a, to = b, rr = p$allRRfit[[1]],
                   lo = p$allRRlow[[1]], hi = p$allRRhigh[[1]])
  }) |>
    purrr::list_rbind() |>
    dplyr::mutate(dplyr::across(c(rr, lo, hi), \(x) x^(per / (to - from))), per = per)
}

# min_risk_value() ----
# Exposure value with the lowest cumulative risk within `range` (e.g. the
# 1st to 99th percentile), for centering a U-shaped curve such as temperature.
# The search is on a grid of step `by`.
min_risk_value <- function(m, range, by = 0.1) {
  p <- predict_cb(m, cen = mean(range), at = seq(range[[1]], range[[2]], by = by))
  p$predvar[which.min(p$allfit)]
}

## ===============================================
#' Piecewise linear knot search ----
## ===============================================

# make_knot_sets() ----
# Candidate inflection points for a piecewise linear exposure-response:
# every combination of n_knots values on a grid of step `by`, from the
# `probs` quantiles of x. Outer quantiles are left out and each segment must
# hold at least `min_share` of the observations, so no slope rests on a few
# points; with two or more knots they must be at least `min_gap` exposure
# units apart.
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

# search_knots() ----
# Fits the exposure-response at every candidate knot set, holding the
# lag-response fixed (lag_spec), and ranks them by AIC. `type` is "bs"
# (a linear B-spline, degree 1, i.e. piecewise linear) or "ns" (a natural
# spline with its interior knots at the candidate positions; n_knots = df - 1).
# The grid is built from the lag 0 column (expo_col). k1 / k2 are the knot
# positions, for plot_knot_search() (k2 is NA unless there are 2 knots).
search_knots <- function(data, lag_cols, lag_spec, n_knots = 1,
                         expo_col = lag_cols[1], adjust = NULL,
                         adjust_cols = NULL, type = c("bs", "ns"), ...) {
  type <- match.arg(type)
  sets <- make_knot_sets(data[[expo_col]], n_knots = n_knots, ...)
  cat(length(sets), "candidate knot sets\n")

  var_specs <- sets |>
    purrr::map(\(k) knot_spec(paste(k, collapse = "_"), type)) |>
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

# knot_spec() ----
# Exposure-response spec at the knots of one search_knots() row, named as in
# its `knots` column (e.g. "5_9_15"): piecewise linear ("bs") or natural spline
# ("ns").
knot_spec <- function(knots, type = c("bs", "ns")) {
  k <- as.numeric(strsplit(knots, "_")[[1]])
  if (match.arg(type) == "bs") list(fun = "bs", degree = 1, knots = k)
  else list(fun = "ns", knots = k)
}

## ===============================================
#' Final model specification ----
## ===============================================

# The specification is just a list of settings (no data, no fitted model), so
# it can be saved as an .rds next to the results and read back in the final
# analysis, which refits it with fit_from_spec().

# trim_rows() ----
# Keeps rows whose trim$col lies within trim$range (inclusive); NULL = no trim.
trim_rows <- function(data, trim) {
  if (is.null(trim)) return(data)
  x <- data[[trim$col]]
  data[which(x >= trim$range[[1]] & x <= trim$range[[2]]), ]
}

# make_spec() ----
#   name:   short label used for the file name (e.g. "pm25")
#   cen:    reference exposure the rate ratios are measured against
#   per:    unit increase the headline RR refers to (NULL if not used)
#   at:     extra exposure values to report (e.g. cold / hot temperature)
#   trim:   list(col = , range = c(lo, hi)), rows outside are dropped
make_spec <- function(name, lag_cols, argvar, arglag, adjust = NULL,
                      adjust_cols = NULL, cluster = NULL, trim = NULL,
                      cen, per = NULL, at = NULL, notes = NULL) {
  stopifnot(is.character(name), length(name) == 1, is.numeric(cen))
  list(name = name, lag_cols = lag_cols, argvar = argvar, arglag = arglag,
       adjust = adjust, adjust_cols = adjust_cols, cluster = cluster,
       trim = trim, cen = cen, per = per, at = at, notes = notes,
       created = Sys.Date())
}

# fit_from_spec() ----
# Refits a saved specification on `data` (applies the row trim first).
fit_from_spec <- function(data, spec) {
  fit_cb(trim_rows(data, spec$trim), spec$lag_cols, spec$argvar, spec$arglag,
         adjust = spec$adjust, adjust_cols = spec$adjust_cols,
         cluster = spec$cluster)
}

# save_model_spec() / load_model_spec() ----
MODEL_BUILDING_DIR <- here::here("results", "analytic", "model_building")

save_model_spec <- function(spec, dir = MODEL_BUILDING_DIR) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(dir, paste0(spec$name, "_final_spec.rds"))
  saveRDS(spec, path)
  invisible(path)
}

load_model_spec <- function(name, dir = MODEL_BUILDING_DIR) {
  readRDS(file.path(dir, paste0(name, "_final_spec.rds")))
}
