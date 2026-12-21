#' Helpers to turn building quality (BCS) building-years into 0/1 flags,
#' collapse them to schools, fill gaps from other survey waves, and average
#' them over the schools assigned to a block group.
#' Used by 09_create_final_analytic_variables.R; no dependencies to run
#' beforehand. The flag definitions follow the "Proposed final analytic
#' variables" section of nysed_bcs_extraction/03_clean_data/06_eda.Rmd.
#' ================================================

## ===============================================
#' Building flags ----
## ===============================================

#' Build the building-level flags from the BCS building-year table
#'
#' The 0/1 flags and counts are made in the nysed_bcs_extraction project
#' (03_clean_data/02_harmonize_variables.R), so their definitions live in one
#' place (see the variable table, 03_clean_data/07_variable_table.R). The four
#' ventilation items are stored as "ok" answers (intakes unblocked, dampers
#' working) or as faults (debris), so they are turned here into 0/1 fault flags
#' that all read the same way (1 = fault). HVAC variables and building age are
#' not used for now.
#'
#' @param bcs The BCS building-year table (bcs_building_year.rds).
#' @return Tibble with one row per building-year: keys, `gsf`, `year_built`,
#'   the building's `students_registered` and `classroom_gsf` and the variables (`NA` where
#'   missing): 0/1 flags leaks_classroom, leaks_other, leaks_roof_active,
#'   leaks_foundation, water_intrusion_any, mold_water_damage, moisture_poor,
#'   intake_hazard_any, intakes_blocked, dampers_not_working, duct_debris,
#'   intake_debris, ventilation_poor_adj, and the counts (0 to 4)
#'   count_water_intrusion and count_ventilation_faults.
build_bq_flags <- function(bcs) {
  bcs |>
    dplyr::mutate(
      year = as.integer(as.character(year)),
      # TRUE = unblocked / working in the survey, so the fault is the opposite
      intakes_blocked = as.integer(!iaq_intakes_unblocked),
      dampers_not_working = as.integer(!iaq_dampers_working),
      duct_debris = as.integer(iaq_duct_debris),
      intake_debris = as.integer(iaq_intake_debris)
    ) |>
    dplyr::select(
      bcs_id, year, beds_district_12, building_id, match_status, ncessch, gsf,
      year_built, students_registered, classroom_gsf,
      leaks_classroom, leaks_other, leaks_roof_active, leaks_foundation,
      water_intrusion_any, count_water_intrusion, mold_water_damage,
      moisture_poor, intake_hazard_any, intakes_blocked, dampers_not_working,
      duct_debris, intake_debris, count_ventilation_faults,
      ventilation_poor_adj
    )
}

## ===============================================
#' Schools and survey waves ----
## ===============================================

#' Building flags by school, from the school match and the campus links
#'
#' A building belongs to the school it was matched to ("primary"). The links
#' table also lists other CCD schools on the same campus with overlapping
#' grades ("campus"); those buildings are added under the other school so a
#' school that shares a campus building still gets values.
#'
#' @param flags Output of `build_bq_flags()`.
#' @param links Building-school links (building_school_links.rds).
#' @param use_campus If FALSE, only primary matches are used.
#' @return `flags` with one row per building x school and a `source` column.
school_building_rows <- function(flags, links, use_campus = TRUE) {
  primary <- flags |>
    dplyr::filter(match_status == "matched", !is.na(ncessch)) |>
    dplyr::mutate(source = "primary")
  if (!use_campus) return(primary)

  campus <- links |>
    dplyr::filter(link_type == "campus") |>
    dplyr::select(bcs_id, campus_ncessch = ncessch) |>
    dplyr::inner_join(dplyr::select(flags, -ncessch), by = "bcs_id") |>
    dplyr::rename(ncessch = campus_ncessch) |>
    dplyr::mutate(source = "campus")

  dplyr::bind_rows(primary, campus)
}

#' Collapse building flags to one value per school and survey wave
#'
#' A school's value is the gross-square-foot-weighted share of its buildings
#' with the flag, over the buildings that have an answer. Buildings without a
#' usable size are weighted by the school's average size (equal weights if no
#' building has one). NA only when no building has an answer. A school's own
#' (primary) buildings are used when it has any in that wave; campus-linked
#' buildings only when it has none (`campus_link` = 1).
#'
#' With `size = TRUE` two school-size variables are added, summed (not
#' averaged) over the school's buildings:
#'   - `enrollment`: registered students over the buildings with a count
#'     (NA if none has one or the total is 0)
#'   - `students_per_1000_sqft`: crowding, students per 1,000 classroom square
#'     feet, as total students over total classroom area (a ratio of sums, not
#'     an average of building ratios), using only buildings that have both
#'     numbers so that students are not counted without their classrooms
#'     (NA if no such building or no classroom area)
#' A campus-linked building (a school with none of its own) brings the whole
#' building's students and classrooms, which it may share with other schools.
#'
#' @param rows Output of `school_building_rows()`.
#' @param vars Names of the flag columns to collapse.
#' @param size Also build `enrollment` and `students_per_1000_sqft`.
#' @return Tibble with `ncessch`, `year`, `campus_link`, the `vars` and, if
#'   `size`, the two size variables.
collapse_to_school <- function(rows, vars, size = FALSE) {
  weighted_share <- \(x, w) {
    ok <- !is.na(x)
    if (!any(ok)) NA_real_ else sum(w[ok] * x[ok]) / sum(w[ok])
  }

  # Sums over a school's buildings; NA when nothing was reported
  sum_or_na <- \(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)

  out <- rows |>
    dplyr::mutate(w = dplyr::if_else(gsf > 0, gsf, NA_real_)) |>
    dplyr::mutate(
      w = dplyr::coalesce(w, if (all(is.na(w))) 1 else mean(w, na.rm = TRUE)),
      .by = c(ncessch, year, source)
    ) |>
    dplyr::summarise(
      dplyr::across(dplyr::all_of(vars), \(x) weighted_share(x, w)),
      enrollment = sum_or_na(students_registered),
      # buildings with both numbers only (see above)
      both_students = sum_or_na(students_registered[!is.na(classroom_gsf)]),
      both_classroom = sum_or_na(classroom_gsf[!is.na(students_registered)]),
      .by = c(ncessch, year, source)
    ) |>
    dplyr::mutate(
      enrollment = dplyr::if_else(enrollment > 0, enrollment, NA_real_),
      students_per_1000_sqft = dplyr::if_else(
        both_students > 0 & both_classroom > 0,
        1000 * both_students / both_classroom, NA_real_
      )
    ) |>
    # primary before campus within a school-wave
    dplyr::arrange(ncessch, year, dplyr::desc(source == "primary")) |>
    dplyr::slice(1, .by = c(ncessch, year)) |>
    dplyr::mutate(campus_link = as.integer(source == "campus"))

  size_cols <- if (size) c("enrollment", "students_per_1000_sqft")
  dplyr::select(out, ncessch, year, campus_link, dplyr::all_of(vars),
                dplyr::all_of(size_cols))
}

#' Fill missing school values from the same school's other survey waves
#'
#' A missing value takes the value of the nearest other wave where the school
#' has one (ties go to the earlier wave). This includes a school that has no
#' building at all in a wave: every school gets a row for every wave first.
#' Each filled variable gets a `<var>_filled` column: 0 observed, 1 filled,
#' NA still missing.
#'
#' @param school_wave Output of `collapse_to_school()`.
#' @param vars Names of the variables to fill.
#' @param waves Survey years every school should have a row for.
#' @return `school_wave` with the filled values, `<var>_filled` columns and a
#'   row for every school x wave (`campus_link` is 0 where the wave had no
#'   buildings).
fill_from_other_wave <- function(school_wave, vars, waves = c(2005L, 2010L, 2015L)) {
  long <- school_wave |>
    tidyr::complete(ncessch, year = waves, fill = list(campus_link = 0L)) |>
    tidyr::pivot_longer(dplyr::all_of(vars), names_to = "var",
                        values_to = "value")

  donors <- long |>
    dplyr::filter(!is.na(value)) |>
    dplyr::select(ncessch, var, donor_year = year, donor_value = value)

  fills <- long |>
    dplyr::filter(is.na(value)) |>
    dplyr::select(ncessch, var, year) |>
    dplyr::inner_join(donors, by = c("ncessch", "var"),
                      relationship = "many-to-many") |>
    dplyr::filter(donor_year != year) |>
    dplyr::arrange(ncessch, var, year, abs(donor_year - year), donor_year) |>
    dplyr::slice(1, .by = c(ncessch, var, year))

  filled <- long |>
    dplyr::left_join(fills, by = c("ncessch", "var", "year")) |>
    dplyr::mutate(
      filled = dplyr::case_when(!is.na(value) ~ 0L,
                                !is.na(donor_value) ~ 1L,
                                .default = NA_integer_),
      value = dplyr::coalesce(value, donor_value)
    )

  values <- filled |>
    dplyr::select(ncessch, year, campus_link, var, value) |>
    tidyr::pivot_wider(names_from = var, values_from = value)
  indicators <- filled |>
    dplyr::select(ncessch, year, var, filled) |>
    dplyr::mutate(var = paste0(var, "_filled")) |>
    tidyr::pivot_wider(names_from = var, values_from = filled)

  dplyr::left_join(values, indicators, by = c("ncessch", "year"))
}

#' Building age of each school in each school year
#'
#' Year built is collapsed to the school the same way as the building flags
#' (gsf-weighted mean over the school's buildings, campus-linked buildings only
#' for a school with none of its own), filled from the school's other survey
#' waves where missing, and the school year takes the most recent wave at or
#' before it. Age is the school year end minus the (weighted mean) year built,
#' so it grows over the years instead of being fixed at the survey year. A
#' negative age (year built after the school year, e.g. a building filled from
#' a later wave that replaced the one standing then) is set to NA.
#'
#' @param bcs The BCS building-year table (bcs_building_year.rds).
#' @param links Building-school links (building_school_links.rds).
#' @param sch_yr_ends School year ends to build (e.g. 2005:2020).
#' @param use_campus If FALSE, only primary matches are used.
#' @return Tibble with `ncessch`, `sch_yr_end`, `building_age` (years) and
#'   `building_age_filled` (0 observed, 1 filled from another wave).
school_year_building_age <- function(bcs, links, sch_yr_ends, use_campus = TRUE) {
  school_wave <- build_bq_flags(bcs) |>
    school_building_rows(links, use_campus = use_campus) |>
    collapse_to_school("year_built") |>
    fill_from_other_wave("year_built")

  tibble::tibble(sch_yr_end = sch_yr_ends,
                 wave = wave_for_school_year(sch_yr_ends)) |>
    dplyr::inner_join(school_wave, by = c("wave" = "year"),
                      relationship = "many-to-many") |>
    dplyr::transmute(ncessch, sch_yr_end,
                     building_age = dplyr::if_else(sch_yr_end >= year_built,
                                                   sch_yr_end - year_built, NA_real_),
                     building_age_filled = year_built_filled)
}

#' Survey wave in effect for each school year end
#'
#' The most recent wave at or before the school year: 2005 to 2009 use the
#' 2005 survey, 2010 to 2014 the 2010 survey, 2015 to 2020 the 2015 survey (there is no later wave, so it carries over).
#'
#' @param sch_yr_end School year end(s).
#' @param waves Survey years.
#' @return Integer vector (NA before the first wave).
wave_for_school_year <- function(sch_yr_end, waves = c(2005L, 2010L, 2015L)) {
  waves[findInterval(sch_yr_end, waves)]
}

## ===============================================
#' Block group cells ----
## ===============================================

#' Average school values over the schools assigned to each cell
#'
#' For each block group x grade x school year: the weighted mean of each
#' variable over the assigned schools that have a value (weights rescaled
#' over those schools), the share of weight that had a value (`<var>_obs`),
#' and the share of the observed weight that was filled from another wave
#' (`<var>_filled`). Also `bq_any_obs` (share of weight on schools with any
#' value) and `campus_link_share` (share of the weight with values that comes
#' from campus-linked buildings). For single-school methods the weight is 1, so
#' the value is that school's value.
#'
#' @param crosswalk_year One year of a crosswalk (bg_id, grade, age,
#'   sch_yr_end, ncessch, weight).
#' @param school_year School x school-year table with the `vars` and their
#'   `<var>_filled` columns.
#' @param vars Names of the variables.
#' @param any_vars Variables that count towards `bq_any_obs` and
#'   `campus_link_share` (a school "has a value" if it has any of these).
#'   Defaults to all `vars`; pass the building quality flags to leave out the
#'   school size variables.
#' @return Tibble with one row per cell.
link_cells <- function(crosswalk_year, school_year, vars, any_vars = vars) {
  fvars <- paste0(vars, "_filled")

  sums <- crosswalk_year |>
    dplyr::select(bg_id, grade, age, sch_yr_end, ncessch, weight) |>
    dplyr::left_join(school_year, by = c("ncessch", "sch_yr_end")) |>
    dplyr::mutate(
      dplyr::across(dplyr::all_of(vars), \(x) weight * dplyr::coalesce(x, 0),
                    .names = "num_{.col}"),
      dplyr::across(dplyr::all_of(vars), \(x) weight * !is.na(x),
                    .names = "den_{.col}"),
      dplyr::across(dplyr::all_of(fvars), \(x) weight * dplyr::coalesce(x, 0),
                    .names = "fnum_{.col}"),
      # Weight on schools with any value, and on those whose values come from
      # a campus-linked building
      has_any = rowSums(!is.na(dplyr::pick(dplyr::all_of(any_vars)))) > 0,
      den_any = weight * has_any,
      num_campus = weight * has_any * dplyr::coalesce(campus_link, 0)
    ) |>
    dplyr::summarise(
      wsum = sum(weight),
      dplyr::across(dplyr::starts_with(c("num_", "den_", "fnum_")), sum),
      .by = c(bg_id, grade, age, sch_yr_end)
    )
  sums$bq_any_obs <- sums$den_any / sums$wsum
  sums$campus_link_share <- dplyr::if_else(
    sums$den_any > 0, sums$num_campus / sums$den_any, NA_real_
  )

  # Value = weighted mean over schools with a value; _obs = share of weight
  # with a value; _filled = share of the observed weight that was filled
  for (v in vars) {
    den <- sums[[paste0("den_", v)]]
    sums[[paste0(v, "_obs")]] <- den / sums$wsum
    sums[[v]] <- dplyr::if_else(den > 0, sums[[paste0("num_", v)]] / den, NA_real_)
    sums[[paste0(v, "_filled")]] <- dplyr::if_else(
      den > 0, sums[[paste0("fnum_", v, "_filled")]] / den, NA_real_
    )
  }

  sums |>
    dplyr::select(bg_id, grade, age, sch_yr_end, bq_any_obs, campus_link_share,
                  dplyr::all_of(c(vars, paste0(vars, "_obs"), fvars)))
}
