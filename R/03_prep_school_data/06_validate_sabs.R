#' Build the SABS validation set for method D: for each non-NYC block group x
#' grade in school year 2013-14 (sch_yr_end 2014), the school whose
#' attendance zone contains the BG population-weighted centroid.
#' Run after 03_build_candidates.R. SABS must be unzipped in
#' data/shape/sabs/SABS_1314/.
#' Output: data/validation/sabs_truth_2014.rds and
#' results/data_prep/school_crosswalks/sabs_truth_summary.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(purrr)
library(tidyr)
library(sf)
library(arrow)
library(readr)
library(here)

source(here("R", "00_helper_functions", "district_shapes.R"))

CRS_WORK <- 5070
SABS_YEAR <- 2014 # SABS 2013-14 = school year ending 2014
NYC_COUNTIES <- c("005", "047", "061", "081", "085")

## ===============================================
#' Imports ----
## ===============================================

# NY only: the file is nationwide (1.1 GB), so filter inside OGR
zones <- sf::st_read(
  here("data", "shape", "sabs", "SABS_1314", "SABS_1314.shp"),
  query = "SELECT * FROM SABS_1314 WHERE stAbbrev = 'NY'", quiet = TRUE
) |>
  st_transform(CRS_WORK) |>
  st_make_valid()

bg_centroids <- readRDS(here("data", "geography", "bg_centroids_2010.rds")) |>
  filter(!substr(bg_id, 3, 5) %in% NYC_COUNTIES)

candidates <- open_dataset(here("data", "candidates")) |>
  filter(sch_yr_end == SABS_YEAR) |>
  select(bg_id, grade, ncessch, n_candidates) |>
  collect()

## ===============================================
#' Zones -> truth ----
## ===============================================

# Usable zones ----
# Zones carry no information about school choice when the district lets
# students choose freely (open enrollment); those are dropped. Defacto zones
# (one-school districts) are kept: block groups are not pre-filtered on the
# number of candidates, and cells with a single candidate are removed below
# (informative), which is the same exclusion made at the cell level. Every
# grade of a zone is kept, since zones are by grade span.
zone_info <- zones |>
  st_drop_geometry() |>
  count(defacto, openEnroll, MultiBdy)
print(zone_info)

usable <- zones |>
  filter(openEnroll != 1) |>
  mutate(
    lograde = pmax(parse_grade_code(gslo), 0L),
    higrade = pmin(parse_grade_code(gshi), 12L)
  ) |>
  filter(!is.na(lograde), !is.na(higrade), lograde <= higrade)

# Centroid in zone ----
# The centroid decides, as in the assignment methods themselves
in_zone <- st_join(bg_centroids["bg_id"], usable["ncessch"], join = st_within,
                   left = FALSE) |>
  st_drop_geometry() |>
  left_join(
    usable |> st_drop_geometry() |> select(ncessch, lograde, higrade),
    by = "ncessch", relationship = "many-to-many"
  ) |>
  mutate(grade = map2(lograde, higrade, seq)) |>
  unnest(grade) |>
  distinct(bg_id, grade, ncessch)

# One "truth" school per cell ----
# Overlapping zones for the same grade (MultiBdy) give no single answer, so
# those cells are dropped rather than guessed
truth <- in_zone |>
  group_by(bg_id, grade) |>
  summarize(n_zones = n(), truth_ncessch = first(ncessch), .groups = "drop") |>
  filter(n_zones == 1) |>
  select(-n_zones)

# Only cells a method could get right ----
# The truth school must be one of our candidates (e.g. not a charter or a
# school without grade enrollment)
truth <- truth |>
  left_join(candidates |> distinct(bg_id, grade, n_candidates),
            by = c("bg_id", "grade")) |>
  mutate(
    # Only use SABS schools that are possible candidates 
    # There are 25 record mismatches, accounting for 0.40% of block-group grades
    # This accounts for 4 unique schools, or 0.23% of all SABS schools.
    in_candidates = !is.na(n_candidates),
    # Only use SABS districts to inform multiple-candidate searches, 
    # since single-school districts are free matches.
    informative = in_candidates & n_candidates > 1
  )

truth_in_set <- truth |>
  inner_join(candidates, by = c("bg_id", "grade", "truth_ncessch" = "ncessch"),
             suffix = c("", "_cand")) |>
  distinct(bg_id, grade) |>
  mutate(truth_is_candidate = TRUE)

truth <- truth |>
  left_join(truth_in_set, by = c("bg_id", "grade")) |>
  mutate(truth_is_candidate = coalesce(truth_is_candidate, FALSE),
         usable_for_tuning = informative & truth_is_candidate) |>
  mutate(level = case_when(grade <= 5 ~ "elementary",
                           grade <= 8 ~ "middle", TRUE ~ "high"))

## ===============================================
#' SABS coverage ----
## ===============================================


## Schools and block groups covered ----
# Denominators are the non-NYC schools and block groups that appear in our 2013-14
# candidate set (i.e. the ones the tuned method can use to assign). "Any zone" counts every NY
# SABS zone; "usable zone" excludes open-enrollment zones;
# "used in tuning" is the final set of cells (see usable_for_tuning above).
bgs_any_zone <- st_join(bg_centroids["bg_id"], zones["ncessch"],
                        join = st_within, left = FALSE) |>
  st_drop_geometry() |>
  distinct(bg_id)

bgs_usable_zone <- distinct(in_zone, bg_id)
tuning_cells <- filter(truth, usable_for_tuning)

cand_schools <- distinct(candidates, ncessch)$ncessch
cand_bgs <- distinct(candidates, bg_id)$bg_id

coverage <- tribble(
  ~unit,          ~measure,                   ~n,
  "schools",      "in candidate set",         length(cand_schools),
  "schools",      "with any SABS zone",       sum(cand_schools %in% zones$ncessch),
  "schools",      "with a usable SABS zone",  sum(cand_schools %in% usable$ncessch),
  "schools",      "used in tuning",           sum(cand_schools %in% tuning_cells$truth_ncessch),
  "block groups", "in candidate set",         length(cand_bgs),
  "block groups", "in any SABS zone",         sum(cand_bgs %in% bgs_any_zone$bg_id),
  "block groups", "in a usable SABS zone",    sum(cand_bgs %in% bgs_usable_zone$bg_id),
  "block groups", "used in tuning",           sum(cand_bgs %in% tuning_cells$bg_id)
) |>
  group_by(unit) |>
  mutate(pct_of_candidate_set = round(100 * n / first(n), 1)) |>
  ungroup()
print(coverage)

## ===============================================
#' Checks ----
## ===============================================

truth_summary <- truth |>
  group_by(level) |>
  summarize(
    n_cells = n(),
    n_bgs = n_distinct(bg_id),
    n_informative = sum(informative),
    n_truth_is_candidate = sum(truth_is_candidate),
    n_usable = sum(usable_for_tuning)
  )
print(truth_summary)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "school_crosswalks"), recursive = TRUE,
           showWarnings = FALSE)

saveRDS(truth, here("data", "validation", "sabs_truth_2014.rds"))
write_csv(truth_summary, here("results", "data_prep", "school_crosswalks", "sabs_truth_summary.csv"))
write_csv(coverage, here("results", "data_prep", "school_crosswalks", "sabs_coverage.csv"))
