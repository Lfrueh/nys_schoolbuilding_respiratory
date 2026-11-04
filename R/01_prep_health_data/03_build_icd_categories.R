#' Build the ICD lookup tables used to label SPARCS diagnoses:
#' (1) icd_cat, the broad chapter-level category (from the hand-made
#' mapping in data/health/icd_categories.xlsx), and
#' (2) resp_icd_cat / resp_group, the respiratory definition (infectious,
#' non-infectious or cause-unspecified) from R/00_helper_functions/resp_icd.R,
#' which is also checked against the code lists.
#' No scripts need to run first (uses the ICD hierarchies in data/health/).
#' Output: data/health/icd_codes.rds, icd_chapters.csv, icd_categories.rds,
#' resp_icd_lookup.rds and results/data_prep/health/resp_icd_*.csv.
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(readr)
library(readxl)
library(stringr)
library(here)

source(here("R", "00_helper_functions", "resp_icd.R"))

HEALTH_DIR <- here("data", "health")

## ===============================================
#' ICD code lists ----
## ===============================================

# Header 1 ----
## ICD-9 and ICD-10 ----
# ICD-9-CM from the icd.data package; ICD-10-CM from the CMS 2025 hierarchy.
# SPARCS stores codes without decimal points, so they are removed here too.
icd9 <- icd.data::icd9cm_hierarchy |>
  tibble::as_tibble() |>
  mutate(across(everything(), as.character)) |>
  transmute(
    icd_vers = "ICD09", dx_cd = code, three_digit, short_desc, long_desc,
    major, chapter, sub_chapter
  )

icd10 <- read_csv(
  here("data", "health", "icd10_diagnosis_hierarchy_2025.csv"),
  show_col_types = FALSE
) |>
  mutate(across(everything(), as.character)) |>
  transmute(
    icd_vers = "ICD10", dx_cd = str_remove(icd10_code, "\\."),
    three_digit = category, short_desc = category_desc,
    long_desc = description,
    # The parenthetical code range is dropped so chapter names match ICD-9
    chapter = str_remove(chapter_desc, "\\s*\\([^\\)]*\\)"),
    sub_chapter = section_desc
  )

# Whitespace in descriptions would stop the joins below from matching
icds <- bind_rows(icd9, icd10) |>
  mutate(across(everything(), str_squish))

write_rds(icds, file.path(HEALTH_DIR, "icd_codes.rds"))
icds |>
  distinct(icd_vers, chapter) |>
  write_csv(file.path(HEALTH_DIR, "icd_chapters.csv"))

## Observed codes ----
# Counts of primary diagnoses among SPARCS inpatients (a frequency table
# saved earlier). Used only to see which unclassified codes actually occur.
observed <- read_csv(
  file.path(HEALTH_DIR, "inpts_PR_dxfreq.csv"), show_col_types = FALSE
) |>
  transmute(icd_vers = DX_VERS_TYPE_CD, dx_cd = as.character(dx_cd),
            n_inpatient_pr = COUNT)

## ===============================================
#' Chapter-level categories (icd_cat) ----
## ===============================================

# Chapters of relevance were mapped by hand in the workbook; anything more
# granular needs a different method. The `codes` column is only a reminder of
# the code range, so it is dropped.
chapter_names <- read_excel(file.path(HEALTH_DIR, "icd_categories.xlsx")) |>
  mutate(chapter = tolower(chapter)) |>
  select(-codes) |>
  mutate(across(everything(), str_squish))

icd_named <- icds |>
  select(icd_vers, dx_cd, chapter) |>
  mutate(chapter = tolower(chapter)) |>
  left_join(chapter_names, by = c("icd_vers", "chapter"))

write_rds(icd_named, file.path(HEALTH_DIR, "icd_categories.rds"))

## ===============================================
#' Respiratory groups ----
## ===============================================

prefixes <- resp_icd_prefixes()

lookup <- icds |>
  select(icd_vers, dx_cd, short_desc) |>
  bind_cols(classify_resp_icd(icds$dx_cd, prefixes)) |>
  filter(!is.na(resp_group))

## ===============================================
#' Checks ----
## ===============================================

# Header 1 ----
## Every prefix matches real codes ----
# A prefix with zero matches is a typo or a code that was never valid
prefix_check <- prefixes |>
  mutate(n_codes = purrr::map2_int(icd_vers, prefix, \(v, p) {
    sum(lookup$icd_vers == v & startsWith(lookup$dx_cd, p))
  }))

print(filter(prefix_check, n_codes == 0))
stopifnot(all(prefix_check$n_codes > 0))

## Respiratory-chapter codes left out ----
# ICD-9 460-519 and ICD-10 J00-J99 are the respiratory chapters. Anything in
# them that is not classified is listed with how often it occurs, so a
# frequent omission can be added on purpose (or left out on purpose).
chapter_codes <- icds |>
  filter(
    (icd_vers == "ICD09" & str_detect(dx_cd, "^(4[6-9][0-9]|5[01][0-9])")) |
      (icd_vers == "ICD10" & str_detect(dx_cd, "^J"))
  ) |>
  anti_join(lookup, by = c("icd_vers", "dx_cd")) |>
  left_join(observed, by = c("icd_vers", "dx_cd")) |>
  mutate(three_digit = str_sub(dx_cd, 1, 3))

left_out <- chapter_codes |>
  group_by(icd_vers, three_digit) |>
  summarize(
    n_codes = n(),
    n_inpatient_pr = sum(n_inpatient_pr, na.rm = TRUE),
    example = first(short_desc),
    .groups = "drop"
  ) |>
  arrange(icd_vers, desc(n_inpatient_pr))

print(left_out |> filter(n_inpatient_pr > 1000), n = 40)

## Observed codes with no hierarchy entry ----
# Codes SPARCS uses that are in neither code list (retired or mistyped);
# prefix matching still classifies them
unlisted <- observed |>
  anti_join(icds, by = c("icd_vers", "dx_cd")) |>
  mutate(cls = classify_resp_icd(dx_cd)$resp_group) |>
  filter(!is.na(cls) | str_detect(dx_cd, "^J|^4[6-9]|^5[01]"))
print(count(unlisted, icd_vers, cls))

## Asthma exacerbation codes ----
# Should be the x1 / x2 fifth-digit codes in ICD-9 and the J45 exacerbation
# and status asthmaticus codes in ICD-10
lookup |>
  filter(asthma_exacerbation) |>
  select(icd_vers, dx_cd, short_desc) |>
  print(n = Inf)

## Group summary ----
group_summary <- lookup |>
  count(icd_vers, resp_icd_cat, resp_group, name = "n_codes")
print(group_summary, n = Inf)

## ===============================================
#' Exports ----
## ===============================================

dir.create(here("results", "data_prep", "health"), recursive = TRUE,
           showWarnings = FALSE)

saveRDS(lookup, file.path(HEALTH_DIR, "resp_icd_lookup.rds"))
write_csv(prefix_check, here("results", "data_prep", "health", "resp_icd_prefix_check.csv"))
write_csv(left_out, here("results", "data_prep", "health", "resp_icd_left_out.csv"))
write_csv(group_summary, here("results", "data_prep", "health", "resp_icd_group_summary.csv"))
