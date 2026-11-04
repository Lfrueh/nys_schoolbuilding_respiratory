#' Helpers to clean the hand-coded district open enrollment table
#' (data/district_openenrollment_info.xlsx) and match it to CCD districts.
#' Used by 00c_clean_open_enrollment.R; no dependencies to run beforehand.
#' ================================================

## ===============================================
#' Cleaning ----
## ===============================================

#' Read and clean the "Table" sheet of the open enrollment spreadsheet
#'
#' Meaning of the hand-coded columns (see the sheet "Notes"):
#' - Intra-district `N`: students must attend their zoned school (attendance
#'   zones are published). `NA_oneschool`: the district has one school per
#'   grade level, so there is no choice to make. `e`, `m`, `h`: open (choice)
#'   enrollment at elementary, middle and/or high school level.
#' - Exceptions for special services, class size balancing or siblings are
#'   NOT counted as open enrollment (district-determined, not parent choice).
#'
#' @param path Path to the xlsx file.
#' @return Tibble, one row per coded district (and year range), with
#'   `beds6` (the 6-digit district code), `min_year`, `max_year`, the raw
#'   `intra`, `inter`, `status`, `source`, `details`, and the cleaned
#'   `open_enrollment` ("Y", "N" or NA), `open_enrollment_type`,
#'   `open_e`/`open_m`/`open_h` (open at that level) and
#'   `open_enrollment_flag` (confidence: high, medium, low).
clean_open_enrollment <- function(path) {
  raw <- readxl::read_excel(path, sheet = "Table", .name_repair = "unique_quiet")

  raw |>
    dplyr::transmute(
      district_name = `District Name`,
      beds6 = stringr::str_pad(as.character(`District code`), 6, pad = "0"),
      min_year = as.integer(`Min Year`),
      max_year = as.integer(`Max Year`),
      status = stringr::str_squish(Status),
      intra = stringr::str_squish(`Intra-district`),
      inter = stringr::str_squish(`Inter-district`),
      details = `Intra-district enrollment details`,
      source = stringr::str_squish(Sources)
    ) |>
    dplyr::mutate(
      coded = !is.na(intra) & status %in% "c",
      # Letters after the code say at which levels there is choice
      # (matched as whole comma-separated letters: "NA_oneschool" contains an h)
      open_e = stringr::str_detect(intra, "(^|,)e(,|$)"),
      open_m = stringr::str_detect(intra, "(^|,)m(,|$)"),
      open_h = stringr::str_detect(intra, "(^|,)h(,|$)"),
      open_enrollment = dplyr::case_when(
        !coded ~ NA_character_,
        open_e | open_m | open_h ~ "Y",
        TRUE ~ "N"
      ),
      open_enrollment_type = dplyr::case_when(
        !coded ~ "not coded",
        open_enrollment == "Y" ~ "open (choice)",
        intra == "NA_oneschool" ~ "one school per grade",
        TRUE ~ "zoned"
      ),
      across(c(open_e, open_m, open_h), \(x) dplyr::if_else(coded, x, NA)),
      # Confidence in the Y/N call:
      # high   = coded, from the district website or board policy, with no
      #          caveat in the notes
      # medium = coded, but from an email / phone call, or with a caveat
      #          (exceptions, requests allowed, choice at only some levels)
      # low    = not coded (called without an answer, excluded, blank)
      open_enrollment_flag = dplyr::case_when(
        !coded ~ "low",
        !is.na(details) | stringr::str_detect(intra, "requests") |
          (open_enrollment == "Y" & !(open_e & open_m & open_h)) |
          !stringr::str_detect(
            stringr::str_to_lower(dplyr::coalesce(source, "")),
            "website|board policy"
          ) ~ "medium",
        TRUE ~ "high"
      )
    ) |>
    dplyr::select(-coded)
}

## ===============================================
#' Matching ----
## ===============================================

#' Match the cleaned open enrollment table to CCD districts by year
#'
#' The spreadsheet's 6-digit district code is the first 6 digits of the NYSED
#' 12-digit code, which the CCD carries as `state_leaid` (with an "NY-" prefix
#' from 2017 on, removed here). A coded row applies
#' to a CCD district in school years inside its Min-Max year range.
#'
#' @param open_enrollment Output of `clean_open_enrollment()`.
#' @param ccd_districts Tibble with `leaid`, `sch_yr_end`, `state_leaid`,
#'   `lea_name`.
#' @return `ccd_districts` with the open enrollment columns; districts not in
#'   the table get `open_enrollment_flag = "not in table"`.
match_open_enrollment <- function(open_enrollment, ccd_districts) {
  keep_cols <- c("beds6", "min_year", "max_year", "open_enrollment",
                 "open_enrollment_type", "open_e", "open_m", "open_h",
                 "open_enrollment_flag", "inter")

  ccd_districts |>
    dplyr::mutate(beds6 = substr(sub("^NY-", "", state_leaid), 1, 6)) |>
    dplyr::left_join(
      dplyr::select(open_enrollment, dplyr::all_of(keep_cols)),
      by = "beds6", relationship = "many-to-many"
    ) |>
    # A code listed twice (e.g. a district that was split) keeps the row whose
    # year range holds the school year
    dplyr::filter(is.na(min_year) |
                    (sch_yr_end >= min_year & sch_yr_end <= max_year)) |>
    dplyr::distinct(leaid, sch_yr_end, .keep_all = TRUE) |>
    dplyr::mutate(
      open_enrollment_flag = dplyr::coalesce(open_enrollment_flag,
                                             "not in table"),
      open_enrollment_type = dplyr::coalesce(open_enrollment_type,
                                             "not in table")
    ) |>
    dplyr::select(-min_year, -max_year)
}
