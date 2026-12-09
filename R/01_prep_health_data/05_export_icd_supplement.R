#' Export the specific ICD-9-CM and ICD-10-CM codes that define the respiratory
#' outcome groups, one row per code, as a CSV for the supplement.
#' Uses the same classification as the analysis (resp_icd_prefixes() and
#' classify_resp_icd() in R/00_helper_functions/resp_icd.R) applied to the full
#' ICD code lists, so the table lists every code that a prefix captures.
#' Run after 03_build_icd_categories.R (needs data/health/icd_codes.rds and
#' inpts_PR_dxfreq.csv). Does not need the encrypted drive.
#' Output: results/supplement/respiratory_icd_codes.csv
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(readr)
library(stringr)
library(here)

source(here("R", "00_helper_functions", "resp_icd.R"))

HEALTH_DIR <- here("data", "health")
OUT_DIR <- here("results", "supplement")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Infections other than the upper respiratory ones, combined in the analyses
# ("other infections"); kept in step with the analysis scripts
OTHER_INFECTIONS <- c("influenza", "acute_lri", "pneumonia", "bronchitis_nos")

## ===============================================
#' Imports ----
## ===============================================

icds <- readRDS(file.path(HEALTH_DIR, "icd_codes.rds"))

# Primary-diagnosis counts among SPARCS inpatients (a frequency table saved
# earlier): only used to find codes that occur in SPARCS but are in neither
# code list
observed <- read_csv(file.path(HEALTH_DIR, "inpts_PR_dxfreq.csv"),
                     show_col_types = FALSE) |>
  transmute(icd_vers = DX_VERS_TYPE_CD, dx_cd = as.character(dx_cd))

## ===============================================
#' Classify every code ----
## ===============================================

# Codes in the ICD lists ----
# Matching is on the code prefix, so every code under a listed prefix is
# included (e.g. all of 493.xx). Codes are stored without the decimal point, as
# in SPARCS.
listed <- icds |>
  select(icd_vers, dx_cd, description = long_desc) |>
  bind_cols(classify_resp_icd(icds$dx_cd)) |>
  filter(!is.na(resp_group)) |>
  mutate(in_icd_code_list = TRUE)

# Codes seen in SPARCS but missing from the lists ----
# Retired or mistyped codes that still start with a respiratory prefix; the
# analysis classifies them by prefix, so they are listed too (flagged).
# Inpatient counts only: outpatient-only codes cannot be found this way.
unlisted_codes <- anti_join(observed, icds, by = c("icd_vers", "dx_cd"))
unlisted <- unlisted_codes |>
  bind_cols(classify_resp_icd(unlisted_codes$dx_cd)) |>
  filter(!is.na(resp_group)) |>
  mutate(description = NA_character_, in_icd_code_list = FALSE)

## ===============================================
#' Supplement table ----
## ===============================================

# Format ----
# Decimal point after the third character (standard display), with the SPARCS
# form (no decimal) kept alongside for matching
codes <- bind_rows(listed, unlisted) |>
  mutate(
    icd_code = if_else(nchar(dx_cd) > 3,
                       paste0(str_sub(dx_cd, 1, 3), ".", str_sub(dx_cd, 4)),
                       dx_cd),
    icd_version = recode(icd_vers, ICD09 = "ICD-9-CM", ICD10 = "ICD-10-CM"),
    respiratory_category = resp_icd_cat,
    diagnosis_group = resp_group,
    # Larger groups used in the analyses; rhinitis, symptoms and respiratory
    # failure are in all respiratory visits only
    analysis_group = case_when(
      resp_group == "asthma" ~ "asthma",
      resp_group == "acute_uri" ~ "acute upper respiratory infection",
      resp_group %in% OTHER_INFECTIONS ~ "other infections",
      .default = "(all respiratory only)"
    )
  ) |>
  arrange(respiratory_category, diagnosis_group, icd_version, dx_cd) |>
  select(icd_version, icd_code, sparcs_code = dx_cd, description,
         respiratory_category, diagnosis_group, analysis_group,
         asthma_exacerbation, in_icd_code_list)

# Observed codes missing from the lists (and so listed with no description):
# none expected, since SPARCS codes are normally valid ICD codes
cat("Codes classified by prefix but absent from the ICD lists:",
    sum(!codes$in_icd_code_list), "\n")

# Checks ----
# Every group has codes in both versions (ICD-10-CM has no separate codes for
# some ICD-9 groups, e.g. 5188x respiratory failure is one J96 code)
codes |>
  count(respiratory_category, diagnosis_group, icd_version, name = "n_codes") |>
  print(n = Inf)

# A code must belong to one group only
stopifnot(!anyDuplicated(codes[c("icd_version", "sparcs_code")]))

## ===============================================
#' Exports ----
## ===============================================

# The in-list flag is only informative when some code is not in the lists
if (all(codes$in_icd_code_list)) codes <- select(codes, -in_icd_code_list)
write_csv(codes, file.path(OUT_DIR, "respiratory_icd_codes.csv"))
