#' Helpers to measure how much of each block group lies in each district.
#' Used by 02_assign_districts.R; no dependencies to run beforehand.
#' ================================================

## ===============================================
#' Overlap ----
## ===============================================

#' Share of each block group's area inside each district polygon
#'
#' Overlap does not depend on grade or school year, so it is computed once
#' per boundary file and expanded to grades and years afterwards.
#'
#' @param bgs sf data frame with `bg_id`, in the working CRS.
#' @param districts sf data frame in the common layout (one boundary year),
#'   same CRS as `bgs`.
#' @return Tibble with one row per block group x district polygon that
#'   overlap: `bg_id`, `leaid`, `district_type`, `lograde`, `higrade`,
#'   `boundary_year`, `pct_bg_area`.
bg_district_overlap <- function(bgs, districts) {
  bgs <- dplyr::mutate(bgs, area_bg = as.numeric(sf::st_area(bgs)))

  sf::st_intersection(bgs, districts) |>
    dplyr::mutate(pct_bg_area = 100 * as.numeric(sf::st_area(geometry)) /
                    area_bg) |>
    sf::st_drop_geometry() |>
    dplyr::select(bg_id, leaid, district_type, lograde, higrade,
                  boundary_year, pct_bg_area)
}

#' Quality flag for the primary district of a block group-grade-year
#'
#' Same cut points as the earlier school_case_assignment project.
#'
#' @param pct_bg_area Percent of the BG area in the primary district.
#' @return Character vector.
overlap_flag <- function(pct_bg_area) {
  dplyr::case_when(
    pct_bg_area > 95 ~ "Excellent",
    pct_bg_area > 75 ~ "Good",
    pct_bg_area > 50 ~ "Fair",
    TRUE ~ "Poor"
  )
}
