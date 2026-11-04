#' Helper for the enrollment / distance weights of methods A and B.
#' Used by 04_method_ab_weights.R; no dependencies to run beforehand.
#' ================================================

#' Weight each candidate school of a block group-grade-year
#'
#' w_ij = enrollment_j^alpha * (1 / distance_ij)^beta, scaled to sum to 1
#' within each block group x grade x school year. Normalizing enrollment and
#' distance first (by their sums, maxima, etc.) would not change the final
#' weights, because the constant cancels when the weights are rescaled, so
#' raw values are used. beta = 0 gives enrollment-only weights (method A).
#'
#' @param candidates Tibble with `bg_id`, `grade`, `sch_yr_end`,
#'   `grade_enrollment` and `dist_m`.
#' @param alpha Exponent on grade-level enrollment.
#' @param beta Exponent on inverse distance (0 ignores distance).
#' @param dist_floor_m Distances below this (m) are raised to it, so a school
#'   at the centroid does not get an infinite weight.
#' @return `candidates` with a `weight` column.
weight_candidates <- function(candidates, alpha, beta, dist_floor_m = 100) {
  candidates |>
    dplyr::mutate(
      raw_weight = grade_enrollment^alpha *
        (1 / pmax(dist_m, dist_floor_m))^beta
    ) |>
    dplyr::group_by(bg_id, grade, sch_yr_end) |>
    dplyr::mutate(weight = raw_weight / sum(raw_weight)) |>
    dplyr::ungroup() |>
    dplyr::select(-raw_weight)
}

#' Keep the single best-scoring school of each block group-grade-year
#'
#' Uses the same score as `weight_candidates()`; the school with the largest
#' weight wins. Exact ties are broken at random (seed set by the caller).
#'
#' @inheritParams weight_candidates
#' @return One row per block group x grade x school year, with `weight = 1`
#'   and the school's original score share in `score_share`.
pick_top_school <- function(candidates, alpha, beta, dist_floor_m = 100) {
  candidates |>
    weight_candidates(alpha, beta, dist_floor_m) |>
    dplyr::mutate(tie_break = stats::runif(dplyr::n())) |>
    dplyr::group_by(bg_id, grade, sch_yr_end) |>
    dplyr::arrange(dplyr::desc(weight), tie_break, .by_group = TRUE) |>
    dplyr::slice(1) |>
    dplyr::ungroup() |>
    dplyr::rename(score_share = weight) |>
    dplyr::mutate(weight = 1) |>
    dplyr::select(-tie_break)
}

#' Grade level used for tuning
#'
#' @param grade Integer grade, 0 = K.
#' @return "elementary" (K-5), "middle" (6-8) or "high" (9-12).
grade_level <- function(grade) {
  dplyr::case_when(grade <= 5 ~ "elementary", grade <= 8 ~ "middle",
                   TRUE ~ "high")
}
