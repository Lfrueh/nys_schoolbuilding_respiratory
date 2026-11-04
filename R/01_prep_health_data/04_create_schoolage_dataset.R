#' Build the school-age (5-17) SPARCS visit dataset for 2005-2019: inpatient
#' and outpatient primary-diagnosis visits with (1) icd_cat, the broad
#' chapter-level category,
#' and (2) resp_icd_cat, which is NA for non-respiratory visits and
#' "infectious", "noninfectious" or "unspecified" for respiratory ones, plus
#' resp_group and asthma_exacerbation. All diagnoses are kept so later scripts
#' can filter on the labels.
#' Run after 02_deduplicate_prdx_data.R and 03_build_icd_categories.R. Needs
#' the encrypted drive mounted.
#' Output: lf-dissertation-data/health-only/ on the encrypted drive,
#' partitioned by nyc and icd_cat.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(data.table)
library(arrow)
library(dplyr)
library(here)

source(here("R", "00_helper_functions", "sparcs_paths.R"))
source(here("R", "00_helper_functions", "resp_icd.R"))

CLEAN_BASE <- sparcs_path("prepare-CCO-dataset", "data", "03_clean_deduplicated")

# Written under its own name so the health-only dataset that
# 02_create-cco-dataset.R reads is not overwritten
SAVE_PATH <- sparcs_path("lf-dissertation-data", "health-only")

# Ages that map to K-12 in the school crosswalks (age 5 = K, 17 = grade 12)
AGE_MIN <- 5
AGE_MAX <- 17

# Study period, as yyyymmdd numbers like admit_dt: 2005-01-01 to 2019-12-31
DATE_MIN <- 20050101
DATE_MAX <- 20191231

NYC_FIPS <- c("36005", "36047", "36061", "36081", "36085")

## ===============================================
#' Imports ----
## ===============================================

# Header 1 ----
## ICD categories ----
icd_categories <- readRDS(here("data", "health", "icd_categories.rds"))
setDT(icd_categories)

## Visits ----
# Filtering to age before collecting keeps the in-memory table small
read_visits <- function(patient_type) {
  visits <- open_dataset(file.path(CLEAN_BASE, patient_type, "parquet")) |>
    dplyr::filter(
      !is.na(dx_cd), !is.na(BG_ID),
      as.numeric(admit_dt) >= DATE_MIN, as.numeric(admit_dt) <= DATE_MAX,
      as.numeric(age) >= AGE_MIN, as.numeric(age) <= AGE_MAX
    ) |>
    dplyr::rename(icd_vers = DX_VERS_TYPE_CD, bg_id = BG_ID) |>
    dplyr::collect() |>
    as.data.table()
  visits[, inpt := as.integer(patient_type == "inpatients")]
  visits
}

inpts <- read_visits("inpatients")
outpts <- read_visits("outpatients")

# Inpatient stays admitted through the ED can appear in both files
health <- rbindlist(list(inpts, outpts), use.names = TRUE, fill = TRUE)
rm(inpts, outpts)

## ===============================================
#' Labels ----
## ===============================================

# Header 1 ----
## Chapter-level category (icd_cat) ----
# A visit whose code is not in the ICD lists keeps icd_cat = NA; the check
# below counts them
health <- icd_categories[health, on = .(icd_vers, dx_cd)]

## Respiratory category ----
# Matching is on the code prefix (see resp_icd_prefixes()), so codes missing
# from the ICD lists are still classified. Non-respiratory visits get NA.
cls <- classify_resp_icd(health$dx_cd, resp_icd_prefixes())

health[, `:=`(
  resp_icd_cat = cls$resp_icd_cat,
  resp_group = cls$resp_group,
  asthma_exacerbation = cls$asthma_exacerbation,
  nyc = as.integer(substr(bg_id, 1, 5) %in% NYC_FIPS)
)]

## ===============================================
#' Checks ----
## ===============================================

# Header 1 ----
## Counts ----
cat("Visits:", format(nrow(health), big.mark = ","), "\n")
cat("Share without an icd_cat (code not in ICD lists):",
    round(100 * mean(is.na(health$icd_cat)), 2), "%\n")

# A missing year (e.g. a file that did not run in step 02) shows up here
cat("\nVisits by admit year:\n")
visits_by_year <- health[, .N, by = .(year = substr(admit_dt, 1, 4))][order(year)]
print(visits_by_year)
stopifnot(
  "a year has under half the typical number of visits" =
    min(visits_by_year$N) > 0.5 * median(visits_by_year$N)
)

cat("\nRespiratory visits by resp_icd_cat and resp_group:\n")
print(health[!is.na(resp_icd_cat), .N, by = .(resp_icd_cat, resp_group)][
  order(resp_icd_cat, -N)])

# Every respiratory group should appear in both ICD versions (ICD-10 starts
# 2015-10-01); a missing combination would mean a prefix was missed
cat("\nRespiratory group by ICD version:\n")
print(dcast(health[!is.na(resp_group), .N, by = .(resp_group, icd_vers)],
            resp_group ~ icd_vers, value.var = "N"))

stopifnot(
  all(as.numeric(health$age) >= AGE_MIN, as.numeric(health$age) <= AGE_MAX),
  all(as.numeric(health$admit_dt) >= DATE_MIN,
      as.numeric(health$admit_dt) <= DATE_MAX)
)

## ===============================================
#' Exports ----
## ===============================================

write_dataset(health, SAVE_PATH, partitioning = c("nyc", "icd_cat"))
