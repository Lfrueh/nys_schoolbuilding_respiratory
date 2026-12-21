#' Fill missing school covariates from the same school's other years
#' Used by 03_prep_school_data/00_get_federal_school_data.R. No libraries are loaded;
#' everything is namespaced.
#' ================================================

# fill_nearest_year() ----
# For each school-year where `var` is missing, take the value from the same
# school's closest year that has one, within `window` years. A tie (equally close
# years before and after) goes to the earlier year. School characteristics change
# slowly, so a nearby year is a better guess than dropping the school-year; the
# window keeps the fill from reaching across big changes (e.g. the community
# eligibility rule that changed free lunch reporting around 2014-15).
#   d: one row per school x school year, columns `ncessch`, `sch_yr_end`, `var`
#   var: name of the column to fill
#   window: furthest gap (years) a value may be carried
#   also: other columns to fill from the same source year (e.g. the locale code
#         alongside locale_group), so they stay consistent
#   flag: name of the logical column that marks filled rows (default `<var>_filled`)
# Returns d with `var` (and `also`) filled and the flag added (FALSE if unfilled).
fill_nearest_year <- function(d, var, window = 2, also = character(),
                              flag = paste0(var, "_filled")) {
  cols <- c(var, also)
  known <- d |>
    dplyr::filter(!is.na(.data[[var]])) |>
    dplyr::select(ncessch, src_yr = sch_yr_end, dplyr::all_of(cols))

  fills <- d |>
    dplyr::filter(is.na(.data[[var]])) |>
    dplyr::select(ncessch, sch_yr_end) |>
    dplyr::inner_join(known, by = "ncessch", relationship = "many-to-many") |>
    dplyr::mutate(gap = abs(sch_yr_end - src_yr)) |>
    dplyr::filter(gap <= window) |>
    dplyr::arrange(gap, src_yr) |>
    dplyr::slice_head(n = 1, by = c(ncessch, sch_yr_end)) |>
    dplyr::select(ncessch, sch_yr_end, dplyr::all_of(cols))

  out <- d |>
    dplyr::mutate(.fill = FALSE)
  idx <- match(paste(fills$ncessch, fills$sch_yr_end),
               paste(out$ncessch, out$sch_yr_end))
  for (cc in cols) out[[cc]][idx] <- fills[[cc]]
  out$.fill[idx] <- TRUE
  names(out)[names(out) == ".fill"] <- flag
  out
}
