#' Helpers for the effect modification analysis (05_effect_modification.R):
#' fit a saved exposure model (spec from model_building.R) with a
#' modifier-by-exposure interaction in the case-crossover design, and pull out
#' the exposure rate ratio at each modifier value, the ratio of those rate
#' ratios and tests of the interaction: a test of the cumulative ratio of rate
#' ratios (the headline, p_interaction) and a joint test of all interaction
#' coefficients, which also reacts to differences in the lag shape (p_joint).
#' Everything is namespaced (no library() calls).
#' ================================================

## ===============================================
#' Fit with an interaction ----
## ===============================================

# fit_cb_em() ----
# Same model as fit_from_spec() plus the interaction of every cross-basis
# column with the modifier: case ~ cb + cb:modifier + adjustment + strata().
# There is no modifier main effect on purpose: the modifier is the same for all
# days of a matched set (same block group, age and month, so the same school
# year), so its main effect is absorbed by the strata. Works for any modifier
# that is constant within a matched set, binary (0/1) or continuous.
# `modifier` can also be several columns (e.g. the "mid" and "high" indicators
# of a three-level modifier, "low" being the reference): each gets its own block
# of interaction columns, in the order given.
fit_cb_em <- function(data, spec, modifier) {
  stopifnot(is.character(modifier), length(modifier) >= 1)
  data <- tibble::as_tibble(trim_rows(data, spec$trim))  # tibble: see fit_cb()
  adjust <- spec$adjust
  needed <- unique(c(spec$lag_cols, unlist(purrr::map(adjust, "lag_cols")),
                     spec$adjust_cols, spec$cluster, modifier))
  data <- data[stats::complete.cases(data[needed]), ]

  cb <- dlnm::crossbasis(as.matrix(data[spec$lag_cols]),
                         argvar = spec$argvar, arglag = spec$arglag)
  # Interaction columns: each cross-basis column times the modifier. Plain
  # matrix (the crossbasis attributes are not needed for the product)
  cb_plain <- matrix(as.numeric(cb), nrow = nrow(cb))
  cb_m <- do.call(cbind, lapply(modifier, \(mod) cb_plain * data[[mod]]))
  colnames(cb_m) <- paste0("int", seq_len(ncol(cb_m)))

  d <- data[c("case", "stratum_id", spec$adjust_cols, spec$cluster)]
  d$cb <- cb
  d$cb_m <- cb_m
  for (nm in names(adjust)) {
    a <- adjust[[nm]]
    d[[paste0("adj_", nm)]] <- dlnm::crossbasis(
      as.matrix(data[a$lag_cols]), argvar = a$argvar, arglag = a$arglag
    )
  }

  adj_terms <- if (length(adjust)) paste0("adj_", names(adjust))
  cluster_term <- if (!is.null(spec$cluster)) paste0("cluster(", spec$cluster, ")")
  f <- stats::reformulate(
    c("cb", "cb_m", adj_terms, spec$adjust_cols, "strata(stratum_id)", cluster_term),
    response = "case"
  )
  # "efron": see fit_cb() (needed for cluster(); same coefficients as "exact")
  fit <- survival::clogit(f, data = d, method = "efron")

  list(cb = cb, fit = fit, k = ncol(cb), modifier = modifier,
       n_mod = length(modifier),
       n_rows = nrow(d), n_cases = sum(d$case),
       n_clusters = if (!is.null(spec$cluster)) dplyr::n_distinct(d[[spec$cluster]]),
       mod_range = range(unlist(data[modifier])))
}

## ===============================================
#' Rate ratios by modifier value ----
## ===============================================

# em_predict() ----
# Exposure rate ratio at one modifier value `mod`. The log rate ratio is linear
# in the modifier, so the coefficients are b_main + mod * b_interaction and the
# variance combines both blocks (including their covariance). With several
# modifier columns `mod` is the vector of their values (e.g. c(1, 0) = "mid",
# c(0, 0) = the reference level); the same formula is written as L b, L V L'
# with L = [I, mod_1 I, ..., mod_J I].
em_predict <- function(m, mod, cen, at) {
  J <- m$n_mod %||% 1L
  stopifnot(length(mod) == J)
  i <- seq_len(m$k)
  idx <- c(i, m$k + seq_len(m$k * J))
  b <- stats::coef(m$fit)[idx]
  V <- stats::vcov(m$fit)[idx, idx, drop = FALSE]
  L <- cbind(diag(m$k), do.call(cbind, lapply(mod, \(x) x * diag(m$k))))
  dlnm::crosspred(m$cb, coef = as.numeric(L %*% b), vcov = L %*% V %*% t(L),
                  model.link = "log", cen = cen, at = at)
}

# cum_contrast() ----
# The row vector L with (log cumulative RR from -> at) = L %*% coefficients of a
# cross-basis. Built by asking crosspred() for each unit coefficient vector, so
# it holds for any exposure-response / lag-response shape. It turns the k
# interaction coefficients of a modifier into the single cumulative contrast
# that the ratio of rate ratios reports.
cum_contrast <- function(cb, from, at) {
  k <- ncol(cb)
  vapply(seq_len(k), \(i) {
    cf <- numeric(k)
    cf[i] <- 1
    dlnm::crosspred(cb, coef = cf, vcov = diag(k), model.link = "log",
                    cen = from, at = at)$allfit
  }, numeric(1))
}

# em_results() ----
# Tidy results for one fitted interaction model, exposure contrast from -> from
# + per:
#   - the rate ratio at each modifier value in `mod_values` (lo, hi)
#   - the ratio of those rate ratios, hi vs lo (> 1: effect larger at hi)
#   - optionally (`step`) the ratio of rate ratios per `step` increase in the
#     modifier, for continuous modifiers where 0 vs 1 is an extreme contrast
# p_interaction is the Wald test of the cumulative ratio of rate ratios (1 df,
# the same quantity as the ratio above; robust variance when clustered). p_joint
# is the joint Wald test of all k interaction coefficients, which also detects
# a different lag shape when the cumulative ratio is about 1. Same on every row.
em_results <- function(m, from, per, mod_values = c(0, 1), step = NULL) {
  at_rr <- \(mod) {
    p <- em_predict(m, mod, cen = from, at = from + per)
    tibble::tibble(estimate = p$allRRfit, lo = p$allRRlow, hi = p$allRRhigh)
  }
  by_level <- purrr::map(mod_values, at_rr) |>
    purrr::list_rbind() |>
    dplyr::mutate(term = paste0("RR at modifier = ", mod_values), .before = 1)

  # The interaction coefficients alone give the exposure contrast per one-unit
  # increase in the modifier (on the log scale), with its standard error
  i <- seq_len(m$k)
  j <- m$k + i
  b <- stats::coef(m$fit)
  V <- stats::vcov(m$fit)
  pint <- dlnm::crosspred(m$cb, coef = b[j], vcov = V[j, j, drop = FALSE],
                          model.link = "log", cen = from, at = from + per)
  ratio <- \(delta, label) {
    tibble::tibble(
      term = label,
      estimate = exp(delta * pint$allfit),
      lo = exp(delta * (pint$allfit - stats::qnorm(0.975) * pint$allse)),
      hi = exp(delta * (pint$allfit + stats::qnorm(0.975) * pint$allse))
    )
  }
  delta_main <- diff(range(mod_values))
  out <- dplyr::bind_rows(
    by_level,
    ratio(delta_main, paste0("Ratio of RRs, modifier ", max(mod_values),
                             " vs ", min(mod_values)))
  )
  if (!is.null(step)) {
    out <- dplyr::bind_rows(out, ratio(step, paste0("Ratio of RRs per ", step,
                                                    " increase in modifier")))
  }

  wald <- as.numeric(t(b[j]) %*% solve(V[j, j, drop = FALSE]) %*% b[j])
  L <- cum_contrast(m$cb, from, from + per)
  est <- sum(L * b[j])
  se <- sqrt(as.numeric(t(L) %*% V[j, j, drop = FALSE] %*% L))
  dplyr::mutate(out,
                p_interaction = 2 * stats::pnorm(-abs(est / se)),
                p_joint = stats::pchisq(wald, df = m$k, lower.tail = FALSE),
                n_rows = m$n_rows, n_cases = m$n_cases,
                n_clusters = m$n_clusters %||% NA_integer_)
}

# em_results_cat() ----
# Same as em_results() for a modifier with several levels (m fitted with one
# indicator column per non-reference level, in the order of `labels[-1]`):
#   - the rate ratio at each level
#   - the ratio of rate ratios for every pair of levels (later vs earlier),
#     e.g. mid vs low, high vs low, high vs mid
# p_interaction is the Wald test of the cumulative ratios of rate ratios of all
# non-reference levels together (J df; robust variance when clustered); p_joint
# is the joint test of all interaction coefficients (k x J df), which also
# reacts to differences in lag shape.
em_results_cat <- function(m, from, per, labels) {
  J <- m$n_mod
  stopifnot(length(labels) == J + 1)
  i <- seq_len(m$k)
  idx <- m$k + seq_len(m$k * J)
  b <- stats::coef(m$fit)[idx]
  V <- stats::vcov(m$fit)[idx, idx, drop = FALSE]

  # Rate ratio at each level (reference level: all indicators 0)
  by_level <- purrr::map(seq_len(J + 1) - 1L, \(j) {
    p <- em_predict(m, as.numeric(seq_len(J) == j), cen = from, at = from + per)
    tibble::tibble(term = paste0("RR at ", labels[j + 1]),
                   estimate = p$allRRfit, lo = p$allRRlow, hi = p$allRRhigh)
  }) |>
    purrr::list_rbind()

  # Selector of the interaction block of level j (zero for the reference)
  sel <- \(j) {
    S <- matrix(0, m$k, m$k * J)
    if (j > 0) S[, (j - 1) * m$k + i] <- diag(m$k)
    S
  }
  pairs <- utils::combn(seq_len(J + 1) - 1L, 2)
  ratios <- purrr::map(seq_len(ncol(pairs)), \(p) {
    a <- pairs[1, p]; z <- pairs[2, p]
    S <- sel(z) - sel(a)
    pr <- dlnm::crosspred(m$cb, coef = as.numeric(S %*% b), vcov = S %*% V %*% t(S),
                          model.link = "log", cen = from, at = from + per)
    tibble::tibble(
      term = paste0("Ratio of RRs, ", labels[z + 1], " vs ", labels[a + 1]),
      estimate = exp(pr$allfit),
      lo = exp(pr$allfit - stats::qnorm(0.975) * pr$allse),
      hi = exp(pr$allfit + stats::qnorm(0.975) * pr$allse)
    )
  }) |>
    purrr::list_rbind()

  wald <- as.numeric(t(b) %*% solve(V) %*% b)
  # cumulative contrast of each level's interaction block (J x k J)
  Lfull <- kronecker(diag(J), t(cum_contrast(m$cb, from, from + per)))
  est <- as.numeric(Lfull %*% b)
  wald_cum <- as.numeric(t(est) %*% solve(Lfull %*% V %*% t(Lfull)) %*% est)
  dplyr::bind_rows(by_level, ratios) |>
    dplyr::mutate(p_interaction = stats::pchisq(wald_cum, df = J, lower.tail = FALSE),
                  p_joint = stats::pchisq(wald, df = m$k * J, lower.tail = FALSE),
                  n_rows = m$n_rows, n_cases = m$n_cases,
                  n_clusters = m$n_clusters %||% NA_integer_)
}

## ===============================================
#' One modifier among several ----
## ===============================================

# em_ratio_block() ----
# Ratio of rate ratios (exposure contrast from -> from + per) for ONE modifier of
# a model fitted with several, fit_cb_em(data, spec, c(main, others)): `block` is
# the modifier's position (1 = the first column given). The interaction terms of
# the other modifiers are in the model, so the ratio is adjusted for them. The
# p-value is the Wald test of the cumulative ratio (1 df), as in em_results().
em_ratio_block <- function(m, from, per, block = 1L) {
  stopifnot(block >= 1, block <= m$n_mod)
  j <- m$k * block + seq_len(m$k)
  b <- stats::coef(m$fit)[j]
  V <- stats::vcov(m$fit)[j, j, drop = FALSE]
  pint <- dlnm::crosspred(m$cb, coef = b, vcov = V, model.link = "log",
                          cen = from, at = from + per)
  L <- cum_contrast(m$cb, from, from + per)
  est <- sum(L * b)
  se <- sqrt(as.numeric(t(L) %*% V %*% L))
  z <- stats::qnorm(0.975)
  tibble::tibble(
    estimate = exp(pint$allfit),
    lo = exp(pint$allfit - z * pint$allse),
    hi = exp(pint$allfit + z * pint$allse),
    p_interaction = 2 * stats::pnorm(-abs(est / se)),
    n_cases = m$n_cases, n_rows = m$n_rows,
    n_clusters = m$n_clusters %||% NA_integer_
  )
}

## ===============================================
#' Exposure-response curves by modifier value ----
## ===============================================

# em_curves() ----
# For a model fitted with ONE modifier (fit_cb_em()), the cumulative
# exposure-response curve at each modifier value in `mod_values` (relative to
# the reference `cen`), and the ratio of those curves, last vs first modifier
# value, at every exposure value in `at`. The ratio is the interaction on the
# rate ratio scale: > 1 where the exposure effect is larger at the higher
# modifier value. For exposures whose whole curve matters (e.g. temperature),
# unlike em_results(), which reads one contrast.
# Returns tibbles `curves` (x, rr, lo, hi, modifier) and `ratio` (x, ratio, lo, hi).
em_curves <- function(m, cen, at, mod_values = c(0, 1)) {
  stopifnot(m$n_mod == 1)
  i <- seq_len(m$k)
  j <- m$k + i
  b <- stats::coef(m$fit)
  V <- stats::vcov(m$fit)

  # (the loop variable is `mv`, not `x`: tibble() would read a later `x` as the
  # exposure column just created, and `modifier` would hold the exposure)
  curves <- purrr::map(mod_values, \(mv) {
    p <- em_predict(m, mv, cen = cen, at = at)
    tibble::tibble(x = p$predvar, rr = p$allRRfit, lo = p$allRRlow,
                   hi = p$allRRhigh, modifier = mv)
  }) |>
    purrr::list_rbind()

  # The interaction coefficients alone give the log of the ratio of the curves
  # per one-unit change of the modifier
  pint <- dlnm::crosspred(m$cb, coef = b[j], vcov = V[j, j, drop = FALSE],
                          model.link = "log", cen = cen, at = at)
  delta <- diff(range(mod_values))
  z <- stats::qnorm(0.975)
  ratio <- tibble::tibble(
    x = pint$predvar,
    ratio = exp(delta * pint$allfit),
    lo = exp(delta * (pint$allfit - z * pint$allse)),
    hi = exp(delta * (pint$allfit + z * pint$allse))
  )
  list(curves = curves, ratio = ratio)
}
