#' Plot helpers and a publication theme. Titles, subtitles and captions are
#' always optional (NULL = left off), so the same plot function serves the
#' exploratory phase (with labels) and the paper (without).
#' Everything is namespaced (no library() calls). Model helpers are in
#' model_building.R.
#' ================================================

## ===============================================
#' Theme, colors, saving ----
## ===============================================

# theme_pub() ----
# Plain white background, black axis lines, light horizontal grid only,
# legend below the plot. Add it to any ggplot.
theme_pub <- function(base_size = 11, base_family = "") {
  ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.line = ggplot2::element_line(linewidth = 0.4, colour = "black"),
      axis.ticks = ggplot2::element_line(linewidth = 0.4, colour = "black"),
      axis.text = ggplot2::element_text(colour = "black"),
      panel.grid.major.y = ggplot2::element_line(colour = "grey92", linewidth = 0.3),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.1)),
      plot.title.position = "plot",
      plot.caption = ggplot2::element_text(colour = "grey35", hjust = 0),
      plot.caption.position = "plot",
      plot.margin = ggplot2::margin(8, 10, 8, 8)
    )
}

# pub_colors() ----
# Okabe-Ito palette (plus grey and wine for series 9 and 10): distinguishable
# with color-vision deficiency and in grayscale print. Reused (with a warning)
# beyond 10 series.
pub_colors <- function(n) {
  pal <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7",
           "#E69F00", "#56B4E9", "#F0E442", "#000000",
           "#999999", "#882255")
  if (n > length(pal)) warning("More than 10 series: colors are reused")
  rep_len(pal, n)
}

# save_plot() ----
# Saves one plot as PNG under `dir` (pass formats = c("png", "pdf") for a
# vector copy too). Returns the file paths invisibly.
save_plot <- function(plot, name, dir, width = 6.5, height = 4.5,
                      formats = "png", dpi = 300) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(dir, paste0(name, ".", formats))
  purrr::walk(paths, \(p) ggplot2::ggsave(p, plot, width = width, height = height,
                                           dpi = dpi, bg = "white"))
  invisible(paths)
}

## ===============================================
#' Exposure-response and lag-response curves ----
## ===============================================

# Data from crosspred() objects ----
# Names matter: a list of predictions is plotted with one color per name.
as_pred_list <- function(preds) {
  if (inherits(preds, "crosspred")) preds <- list(model = preds)
  stopifnot(!is.null(names(preds)))
  preds
}

# Cumulative (all lags) curve
cb_overall_df <- function(pred) {
  tibble::tibble(x = pred$predvar, rr = pred$allRRfit,
                 lo = pred$allRRlow, hi = pred$allRRhigh)
}

# Lag curve at one exposure value; the value has to be in the prediction grid
# (add it to `at` when calling predict_cb())
cb_lag_df <- function(pred, at) {
  i <- which.min(abs(pred$predvar - at))
  if (abs(pred$predvar[i] - at) > 1e-6) {
    stop("Exposure ", at, " is not in the prediction grid; add it to `at` in predict_cb()")
  }
  tibble::tibble(
    at = at,
    lag = as.integer(sub("lag", "", colnames(pred$matRRfit))),
    rr = pred$matRRfit[i, ], lo = pred$matRRlow[i, ], hi = pred$matRRhigh[i, ]
  )
}

# plot_er() ----
# Cumulative exposure-response curve(s) with 95% CI. `preds` is one crosspred
# object or a named list of them (one color per name, e.g. linear vs
# piecewise). vline marks e.g. the knots or the minimum-risk value.
plot_er <- function(preds, xlab = "Exposure", ylab = "Cumulative rate ratio",
                    vline = NULL, ci = TRUE, title = NULL, subtitle = NULL,
                    caption = NULL) {
  preds <- as_pred_list(preds)
  d <- purrr::imap(preds, \(p, nm) dplyr::mutate(cb_overall_df(p), model = nm)) |>
    purrr::list_rbind() |>
    dplyr::mutate(model = factor(model, levels = names(preds)))

  g <- ggplot2::ggplot(d, ggplot2::aes(x, rr, colour = model, fill = model)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                        colour = "grey40", linewidth = 0.3)
  if (!is.null(vline)) {
    g <- g + ggplot2::geom_vline(xintercept = vline, linetype = "dotted",
                                 colour = "grey50", linewidth = 0.3)
  }
  # ci = FALSE leaves the bands off (many overlapping curves)
  if (ci) {
    g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                                  alpha = 0.15, colour = NA)
  }
  g <- g +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_colour_manual(values = pub_colors(length(preds))) +
    ggplot2::scale_fill_manual(values = pub_colors(length(preds))) +
    ggplot2::labs(x = xlab, y = ylab, title = title, subtitle = subtitle,
                  caption = caption) +
    theme_pub()
  if (length(preds) == 1) g <- g + ggplot2::theme(legend.position = "none")
  g
}

# rr_log_axis() ----
# Log x axis for rate-ratio forest plots (0.5 -> 1 is the same distance as
# 1 -> 2), with labelled ticks inside the plotted range and faint vertical
# gridlines to read effect sizes. Add it to a plot with +.
# `ticks`: labelled values. NULL (default) picks round values that suit the
# range: the coarsest step (0.5, 0.1, 0.05, 0.02, 0.01) that gives at least 4
# labels, so plots where every estimate is close to 1 still get number labels.
# `minor`: spacing of the faint gridlines.
rr_log_axis <- function(ticks = NULL, minor = 0.05) {
  coarse <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4,
              1.5, 1.75, 2, 2.5, 3, 4)
  pick <- \(lim, cand) cand[cand >= min(lim) * 0.99 & cand <= max(lim) * 1.01]
  breaks <- \(lim) {
    if (!is.null(ticks)) return(pick(lim, ticks))
    for (step in c(NA, 0.1, 0.05, 0.02, 0.01)) {
      cand <- if (is.na(step)) coarse else round(seq(0.5, 4, by = step), 2)
      b <- pick(lim, cand)
      if (length(b) >= 4) return(b)
    }
    b
  }
  list(
    ggplot2::scale_x_log10(
      breaks = breaks,
      minor_breaks = \(lim) {
        step <- if (diff(range(lim)) < 0.2) min(minor, 0.01) else minor
        seq(0.5, 4, by = step)
      }
    ),
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = "grey88", linewidth = 0.3),
      panel.grid.minor.x = ggplot2::element_line(colour = "grey94", linewidth = 0.25)
    )
  )
}

# plot_lag() ----
# Lag-response curve(s) at one or more exposure values (`at`, compared with
# the reference the predictions were centered on), one panel per value.
# `preds` as in plot_er(). `shapes`: NULL (circles), one shape number for every
# line, or a vector named by the prediction names (one shape per line, shown in
# the legend). The legend gets two columns when there are more than 4 lines.
plot_lag <- function(preds, at, at_labels = paste("Exposure =", at),
                     xlab = "Lag (days)", ylab = "Rate ratio", ci = TRUE,
                     title = NULL, subtitle = NULL, caption = NULL,
                     shapes = NULL) {
  preds <- as_pred_list(preds)
  d <- purrr::imap(preds, \(p, nm) {
    purrr::map(at, \(a) cb_lag_df(p, a)) |>
      purrr::list_rbind() |>
      dplyr::mutate(model = nm)
  }) |>
    purrr::list_rbind() |>
    dplyr::mutate(
      model = factor(model, levels = names(preds)),
      # .env$ = the function argument, not the `at` column of the data
      panel = factor(.data$at, levels = .env$at, labels = .env$at_labels)
    )
  plot_lag_df(d, xlab = xlab, ylab = ylab, ci = ci, title = title,
              subtitle = subtitle, caption = caption, shapes = shapes)
}

# plot_lag_df() ----
# The drawing half of plot_lag(), for a table of lag-specific rate ratios (e.g. read
# from a results CSV, so a plot can be redrawn without refitting).
#   d: columns lag, rr, lo, hi, `model` (factor: one line per level) and `panel`
#      (factor: one panel per level; one level = no panels)
# Other arguments as in plot_lag().
plot_lag_df <- function(d, xlab = "Lag (days)", ylab = "Rate ratio", ci = TRUE,
                        title = NULL, subtitle = NULL, caption = NULL,
                        shapes = NULL) {
  n_lines <- nlevels(d$model)
  g <- ggplot2::ggplot(d, ggplot2::aes(lag, rr, colour = model, fill = model)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed",
                        colour = "grey40", linewidth = 0.3)
  if (ci) {
    g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi),
                                  alpha = 0.15, colour = NA)
  }
  g <- g + ggplot2::geom_line(linewidth = 0.7)
  if (length(shapes) > 1) {
    # one shape per line, matched on the line names
    g <- g +
      ggplot2::geom_point(ggplot2::aes(shape = model), size = 2) +
      ggplot2::scale_shape_manual(values = shapes)
  } else {
    g <- g + ggplot2::geom_point(size = if (is.null(shapes)) 1.4 else 2,
                                 shape = if (is.null(shapes)) 16 else shapes)
  }
  g <- g +
    ggplot2::scale_x_continuous(breaks = scales::breaks_width(1)) +
    ggplot2::scale_colour_manual(values = pub_colors(n_lines)) +
    ggplot2::scale_fill_manual(values = pub_colors(n_lines)) +
    ggplot2::labs(x = xlab, y = ylab, title = title, subtitle = subtitle,
                  caption = caption) +
    theme_pub()
  if (nlevels(d$panel) > 1) g <- g + ggplot2::facet_wrap(~ panel)
  if (n_lines == 1) g <- g + ggplot2::theme(legend.position = "none")
  if (n_lines > 4) {
    g <- g + ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2),
                             fill = ggplot2::guide_legend(ncol = 2),
                             shape = ggplot2::guide_legend(ncol = 2))
  }
  g
}

# plot_knot_search() ----
# One knot: AIC (minus the best) against the knot position; a dip shows where
# the data locate the inflection, a flat line means they do not. Two knots:
# the same on a grid of both positions (x marks the best; differences above
# `cap` are shown at the cap so the near-best models stay visible). Three
# knots cannot be drawn this way: read the table.
plot_knot_search <- function(res, cap = 20, title = NULL, subtitle = NULL,
                             caption = NULL) {
  if (all(is.na(res$k2))) {
    g <- ggplot2::ggplot(res, ggplot2::aes(k1, dAIC)) +
      ggplot2::geom_hline(yintercept = 2, linetype = "dotted") +
      ggplot2::geom_line() +
      ggplot2::geom_point() +
      ggplot2::labs(x = "Knot position", y = "AIC minus best AIC")
  } else {
    g <- ggplot2::ggplot(res, ggplot2::aes(k1, k2, fill = dAIC)) +
      ggplot2::geom_tile() +
      ggplot2::geom_point(data = dplyr::slice_min(res, AIC, n = 1), shape = 4,
                          size = 3, color = "white") +
      ggplot2::scale_fill_viridis_c(direction = -1, limits = c(0, cap),
                                    oob = scales::squish) +
      ggplot2::labs(x = "Lower knot", y = "Upper knot",
                    fill = "AIC minus\nbest AIC")
  }
  # theme_pub() hides legend titles; the fill scale of the 2-knot grid needs its
  # title back
  g + ggplot2::labs(title = title, subtitle = subtitle, caption = caption) +
    theme_pub() +
    ggplot2::theme(legend.title = ggplot2::element_text())
}
