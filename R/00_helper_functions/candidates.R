#' Helpers to build the candidate schools of each block group-grade-year.
#' Used by 03_build_candidates.R; no dependencies to run beforehand.
#' ================================================

## ===============================================
#' District choice ----
## ===============================================

#' Pick the district that serves each block group x grade x year
#'
#' Takes the district with the largest area overlap among those that run a
#' school for the grade. Where that is not the largest-overlap district
#' overall (it has no school for the grade), `district_fallback` is TRUE.
#' Cells where no overlapping district runs a school are dropped.
#'
#' @param bg_grade_district Output of 02_assign_districts.R (all districts
#'   with >= 1% overlap), with `is_primary` and `district_has_school`.
#' @return Tibble with one row per block group x grade x year: the chosen
#'   `leaid`, its `pct_bg_area`, `district_fallback` and `overlap_flag`
#'   recomputed for the chosen district.
pick_serving_district <- function(bg_grade_district) {
  bg_grade_district |>
    dplyr::filter(district_has_school) |>
    dplyr::group_by(bg_id, grade, sch_yr_end) |>
    dplyr::slice_max(pct_bg_area, n = 1, with_ties = FALSE) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      district_fallback = !is_primary,
      overlap_flag = overlap_flag(pct_bg_area)
    ) |>
    dplyr::select(bg_id, grade, age, sch_yr_end, boundary_year, leaid,
                  pct_bg_area, overlap_flag, district_fallback)
}

## ===============================================
#' Distances ----
## ===============================================

#' Add the straight-line distance from the BG centroid to each school
#'
#' Distances are computed on coordinates in the working CRS instead of with
#' sf::st_distance(), which is slow for millions of pairs.
#'
#' @param candidates Tibble with `bg_id`, `latitude`, `longitude` (school).
#' @param bg_centroids sf points with `bg_id`, in the working CRS.
#' @param crs_work EPSG code of the working CRS.
#' @return `candidates` with `dist_m` (NA where the school has no coordinates).
add_centroid_distance <- function(candidates, bg_centroids, crs_work) {
  bg_xy <- bg_centroids |>
    dplyr::mutate(
      bg_x = sf::st_coordinates(geometry)[, 1],
      bg_y = sf::st_coordinates(geometry)[, 2]
    ) |>
    sf::st_drop_geometry() |>
    dplyr::select(bg_id, bg_x, bg_y)

  with_coords <- candidates |>
    dplyr::filter(!is.na(latitude), !is.na(longitude))
  school_xy <- with_coords |>
    dplyr::distinct(latitude, longitude) |>
    sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4269,
                 remove = FALSE) |>
    sf::st_transform(crs_work)
  school_xy <- school_xy |>
    dplyr::mutate(
      sch_x = sf::st_coordinates(geometry)[, 1],
      sch_y = sf::st_coordinates(geometry)[, 2]
    ) |>
    sf::st_drop_geometry()

  candidates |>
    dplyr::left_join(bg_xy, by = "bg_id") |>
    dplyr::left_join(school_xy, by = c("latitude", "longitude")) |>
    dplyr::mutate(dist_m = sqrt((bg_x - sch_x)^2 + (bg_y - sch_y)^2)) |>
    dplyr::select(-bg_x, -bg_y, -sch_x, -sch_y)
}
