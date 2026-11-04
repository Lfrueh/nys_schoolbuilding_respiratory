#' Helpers to load NY school district polygons from the different vintages
#' (files from NHGIS / NCES for school years up to 2010, tigris after) into
#' one common layout.
#' Used by 01_prep_geography.R; no dependencies to run beforehand.
#' ================================================

## ===============================================
#' Common layout ----
## ===============================================

#' Convert a TIGER grade code to a number
#'
#' PreK and K both become 0 because the crosswalk starts at age 5 (K).
#' Codes that are not a grade (UG, blanks) become NA.
#'
#' @param x Character vector of TIGER grade codes ("PK", "KG", "01", "12").
#' @return Integer vector.
parse_grade_code <- function(x) {
  x <- toupper(trimws(as.character(x)))
  dplyr::case_when(
    x %in% c("PK", "KG", "K", "00") ~ 0L,
    stringr::str_detect(x, "^[0-9]{1,2}$") ~ suppressWarnings(as.integer(x)),
    TRUE ~ NA_integer_
  )
}

#' Put one district layer into the common layout
#'
#' Vintages name the same fields differently (STATEFP10 / GEOID10 in the 2010
#' files, GEOID in 2007-08, ELSDIDFP / SCSDIDFP / UNSDIDFP in 2009), so the
#' "10" suffix is dropped and the first available ID field is used.
#'
#' @param x sf data frame, NY only.
#' @param boundary_year School year end the layer stands for.
#' @param district_type "elementary", "secondary", "unified" or NA when a
#'   layer mixes types.
#' @return sf data frame with `leaid`, `dist_name`, `lograde`, `higrade`,
#'   `boundary_year`, `district_type`.
standardize_district_layer <- function(x, boundary_year, district_type = NA) {
  # Rename attributes only; the geometry column must keep its name
  geom <- attr(x, "sf_column")
  is_attr <- names(x) != geom
  names(x)[is_attr] <- toupper(sub("10$", "", names(x)[is_attr]))
  id_fields <- intersect(
    c("GEOID", "ELSDIDFP", "SCSDIDFP", "UNSDIDFP"), names(x)
  )
  stopifnot(length(id_fields) > 0)

  x |>
    dplyr::mutate(
      leaid = dplyr::coalesce(!!!purrr::map(id_fields, \(f) as.character(x[[f]]))),
      dist_name = NAME,
      lograde = parse_grade_code(LOGRADE),
      higrade = parse_grade_code(HIGRADE),
      boundary_year = boundary_year,
      district_type = district_type
    ) |>
    dplyr::select(leaid, dist_name, lograde, higrade, boundary_year,
                  district_type) |>
    # Vintages name the geometry column differently ("_ogr_geometry_" vs
    # "geometry"); bind_rows() would leave the second kind empty
    sf::st_set_geometry("geometry")
}

## ===============================================
#' Readers ----
## ===============================================

#' Read the NY rows of the shapefile in a folder
#'
#' Reads only state 36 through an OGR SQL filter because the files are
#' national (up to 300 MB). The state field is "STATEFP" or "STATEFP10" and
#' is text or numeric depending on the vintage, so it is detected first.
#'
#' @param folder Folder holding one shapefile.
#' @return sf data frame with the file's original fields.
read_ny_shapefile <- function(folder) {
  shp <- list.files(folder, pattern = "\\.shp$", full.names = TRUE)
  stopifnot(length(shp) == 1)
  layer <- tools::file_path_sans_ext(basename(shp))

  head1 <- sf::st_read(
    shp, query = paste("SELECT * FROM", layer, "LIMIT 1"), quiet = TRUE
  )
  state_field <- intersect(c("STATEFP", "STATEFP10"), names(head1))[1]
  state_value <- if (is.character(head1[[state_field]])) "'36'" else "36"

  sf::st_read(
    shp,
    query = paste0(
      "SELECT * FROM ", layer, " WHERE ", state_field, " = ", state_value
    ),
    quiet = TRUE
  )
}

#' Pull NY school districts from tigris for one year, all three types
#'
#' @param year tigris year (2011 or later).
#' @return sf data frame in the common layout.
read_tigris_districts <- function(year) {
  purrr::map(c("elementary", "secondary", "unified"), \(type) {
    tigris::school_districts(
      state = "NY", type = type, year = year, progress_bar = FALSE
    ) |>
      standardize_district_layer(year, type)
  }) |>
    dplyr::bind_rows()
}
