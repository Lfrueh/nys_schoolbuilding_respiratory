#' Prepare the geography for the crosswalks: 2010 block groups, their
#' population-weighted centroids, and NY school district polygons for each
#' school year end 2005-2020. Needs internet for tigris and the Census
#' centroid file, and the folders in data/shape/older_district_shapefiles/.
#' Output: data/shape/bg2010_ny.rds, data/shape/districts_ny.rds,
#' data/geography/bg_centroids_2010.rds (all in EPSG:5070).
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(sf)
library(readr)
library(here)

source(here("R", "00_helper_functions", "district_shapes.R"))

dir.create(here("data", "geography"), showWarnings = FALSE)

# Equal-area CRS, so one projection serves both area overlap and distance.
# Distance error is under ~1% in NY, small next to centroid / geocode error.
CRS_WORK <- 5070

OLD_SHAPES <- here("data", "shape", "older_district_shapefiles")
CENPOP_URL <- paste0(
  "https://www2.census.gov/geo/docs/reference/cenpop2010/blkgrp/",
  "CenPop2010_Mean_BG36.txt"
)

# Which boundary file stands for each school year end. TIGER year Y shows the
# districts of school year (Y-1)-Y. There is no file for 2005 or 2007, so the
# nearest one is used and flagged through `boundary_year` != `sch_yr_end`.
BOUNDARY_FOR <- tibble(
  sch_yr_end = 2005:2020,
  boundary_year = c(2006, 2006, 2008, 2008, 2009, 2010, 2011:2020)
)

## ===============================================
#' Block groups ----
## ===============================================

# Header 1 ----
## Boundaries ----
# Cartographic (shoreline-clipped) boundaries so that water does not count
# as BG area when overlap with districts is computed.
bgs <- tigris::block_groups(
  state = "NY", cb = TRUE, year = 2010, progress_bar = FALSE
) |>
  # The 2010 cartographic files only carry GEO_ID ("1500000US" + 12-digit id)
  transmute(bg_id = sub("^1500000US", "", GEO_ID)) |>
  st_transform(CRS_WORK) |>
  st_make_valid()

stopifnot(!anyDuplicated(bgs$bg_id), all(nchar(bgs$bg_id) == 12))

## Population-weighted centroids ----
# Census file, not the geometric centroid: kids live where the people are.
bg_centroids <- read_csv(CENPOP_URL, show_col_types = FALSE) |>
  transmute(
    bg_id = paste0(
      STATEFP, COUNTYFP, TRACTCE, BLKGRPCE
    ),
    population = POPULATION,
    latitude = LATITUDE,
    longitude = LONGITUDE
  ) |>
  st_as_sf(coords = c("longitude", "latitude"), crs = 4269, remove = FALSE) |>
  st_transform(CRS_WORK)

## ===============================================
#' District polygons ----
## ===============================================

# Header 1 ----
## Older vintages (unzipped folders) ----
older_layers <- tribble(
  ~folder, ~boundary_year, ~district_type,
  "SCHOOLDISTRICT_SY0506_2007", 2006, NA,
  "SCHOOLDISTRICT_SY0708_2008", 2008, NA,
  "nhgis0004_shapefile_tl2009_us_sd_elm_2009", 2009, "elementary",
  "nhgis0004_shapefile_tl2009_us_sd_sec_2009", 2009, "secondary",
  "nhgis0004_shapefile_tl2009_us_sd_uni_2009", 2009, "unified",
  "nhgis0004_shapefile_tl2010_us_sd_elm_2010", 2010, "elementary",
  "nhgis0004_shapefile_tl2010_us_sd_sec_2010", 2010, "secondary",
  "nhgis0004_shapefile_tl2010_us_sd_uni_2010", 2010, "unified"
)

districts_old <- pmap(older_layers, \(folder, boundary_year, district_type) {
  cat("reading", folder, "\n")
  read_ny_shapefile(file.path(OLD_SHAPES, folder)) |>
    standardize_district_layer(boundary_year, district_type) |>
    st_transform(CRS_WORK)
}) |>
  bind_rows()

## Newer vintages (tigris) ----
districts_new <- map(2011:2020, \(y) {
  cat("tigris", y, "\n")
  read_tigris_districts(y) |>
    st_transform(CRS_WORK)
}) |>
  bind_rows()

# One layer per boundary year; a school year end borrows the layer in
# BOUNDARY_FOR (2005 and 2007 reuse a neighbouring year, so the same polygon
# appears under two boundary years only through this join, not here).
districts <- bind_rows(districts_old, districts_new) |>
  st_make_valid()

## ===============================================
#' Checks ----
## ===============================================

# Header 1 ----
## Grade ranges ----
# LOGRADE / HIGRADE must be filled in, or districts cannot be matched to an age
districts |>
  st_drop_geometry() |>
  group_by(boundary_year) |>
  summarize(
    n = n(),
    n_no_grades = sum(is.na(lograde) | is.na(higrade)),
    n_leaid_dup = n() - n_distinct(leaid, district_type)
  ) |>
  print(n = Inf)

## BG coverage ----
cat("BGs:", nrow(bgs), " centroids:", nrow(bg_centroids),
    " BGs without centroid:", sum(!bgs$bg_id %in% bg_centroids$bg_id), "\n")

## ===============================================
#' Exports ----
## ===============================================

saveRDS(bgs, here("data", "shape", "bg2010_ny.rds"))
saveRDS(districts, here("data", "shape", "districts_ny.rds"))
saveRDS(BOUNDARY_FOR, here("data", "geography", "boundary_for_sch_yr_end.rds"))
saveRDS(bg_centroids, here("data", "geography", "bg_centroids_2010.rds"))
