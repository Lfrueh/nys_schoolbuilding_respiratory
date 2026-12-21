#' Helpers to pull the CCD school directory and grade-level enrollment from
#' the Urban Institute Education Data Portal.
#' Used by 00_get_federal_school_data.R; no dependencies to run beforehand.
#' ================================================

## ===============================================
#' Pulling ----
## ===============================================

#' Retry a portal call a few times, since the API sometimes drops requests
#'
#' @param call_fn Function with no arguments that returns the pulled data.
#' @param tries Number of attempts; waits 5 s longer after each failure.
#' @return Tibble.
retry_portal <- function(call_fn, tries = 3) {
  for (k in seq_len(tries)) {
    pulled <- tryCatch(call_fn(), error = function(e) NULL)
    if (!is.null(pulled) && nrow(pulled) > 0) {
      return(tibble::as_tibble(pulled))
    }
    Sys.sleep(5 * k)
  }

  cli::cli_abort("Portal call failed after {tries} tries.")
}

#' Pull one year of the NY CCD directory
#'
#' @param year Portal year (fall year of the school year).
#' @param fips State FIPS code.
#' @return Tibble, one row per school.
pull_directory_year <- function(year, fips = 36) {
  retry_portal(\(...) {
    educationdata::get_education_data(
      level = "schools", source = "ccd", topic = "directory",
      filters = list(year = year, fips = fips), verbose = FALSE
    )
  })
}

#' Pull one year of grade-level enrollment (all races and sexes combined)
#'
#' @param year Portal year (fall year of the school year).
#' @param fips State FIPS code.
#' @param grades Portal grade labels. Kindergarten is "k", not 0.
#' @return Tibble with `ncessch`, `grade` (0 = K, 1-12) and `enrollment`.
pull_grade_enrollment_year <- function(year, fips = 36,
                                       grades = c("k", 1:12)) {
  pulled <- retry_portal(\(...) {
    educationdata::get_education_data(
      level = "schools", source = "ccd", topic = "enrollment",
      filters = list(year = year, fips = fips, grade = grades),
      verbose = FALSE
    )
  })

  pulled |>
    dplyr::filter(race == 99, sex == 99) |>
    dplyr::select(ncessch, grade, enrollment)
}

## ===============================================
#' Cleaning ----
## ===============================================

#' Recode the portal's special codes (-1, -2, -3) to NA
#'
#' @param x Numeric vector.
#' @return Numeric vector.
na_special_codes <- function(x) {
  dplyr::if_else(x %in% c(-1, -2, -3), NA_real_, as.numeric(x))
}

#' Flag schools that are outside the crosswalk universe
#'
#' Charters, BOCES and special education / Special Act schools are dropped
#' because they do not serve a BG by residence. The portal's school directory
#' has no agency type, so BOCES and Special Act are read from the LEA name.
#'
#' @param directory Output of `pull_directory_year()`.
#' @return `directory` with `exclude_reason` (NA when kept) and `nyc`.
flag_excluded_schools <- function(directory) {
  nyc_counties <- c("36005", "36047", "36061", "36081", "36085")
  lea <- tolower(directory$lea_name)

  directory |>
    dplyr::mutate(
      nyc = as.integer(county_code %in% nyc_counties),
      exclude_reason = dplyr::case_when(
        stringr::str_detect(lea, "\\bboces\\b") ~ "boces",
        charter == 1 | stringr::str_detect(lea, "charter") ~ "charter",
        school_type == 2 | stringr::str_detect(lea, "special act") ~
          "special_ed",
        TRUE ~ NA_character_
      )
    )
}

#' Pull one year of school enrollment by race (all grades, both sexes)
#'
#' CCD race categories are mutually exclusive and Hispanic is its own
#' category, so "white" here is non-Hispanic white.
#'
#' @param year Portal year (fall year of the school year).
#' @param fips State FIPS code.
#' @return Tibble with `ncessch`, `race` (1 white, 2 Black, 3 Hispanic,
#'   99 total) and `enrollment`.
pull_race_enrollment_year <- function(year, fips = 36) {
  retry_portal(\(...) {
    educationdata::get_education_data(
      level = "schools", source = "ccd", topic = "enrollment",
      subtopic = "race",
      filters = list(year = year, fips = fips, grade = 99),
      verbose = FALSE
    )
  }) |>
    dplyr::filter(sex == 99, race %in% c(1, 2, 3, 99)) |>
    dplyr::select(ncessch, race, enrollment)
}
