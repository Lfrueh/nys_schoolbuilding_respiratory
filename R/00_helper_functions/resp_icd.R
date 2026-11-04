#' Helpers that define the respiratory outcome groups by ICD code and classify
#' diagnosis codes into them.
#' Used by 03_build_icd_categories.R and 04_create_schoolage_dataset.R; no
#' dependencies to run beforehand.
#' ================================================

## ===============================================
#' Code definitions ----
## ===============================================

#' Respiratory ICD code prefixes, by group and infectious vs not
#'
#' One row per code prefix. A diagnosis belongs to a row when its code starts
#' with the prefix, so "J02" covers J02.0, J02.8 and J02.9 and "4660" covers
#' 466.0. SPARCS stores codes without the decimal point.
#' ICD-9 (numeric) and ICD-10 (starts with J) codes can never share a prefix,
#' so the version column is for reading only and matching ignores it.
#'
#' resp_icd_cat:
#' - infectious = acute respiratory infections: upper respiratory (colds,
#'   sinusitis, pharyngitis, tonsillitis, laryngitis, croup), influenza,
#'   pneumonia, and acute bronchitis / bronchiolitis.
#' - noninfectious = asthma and rhinitis (allergic and chronic).
#' - unspecified = respiratory codes that do not say whether the cause is an
#'   infection: cough / wheeze / breathing symptoms (R05, R06; 786.0-786.2),
#'   bronchitis not specified as acute or chronic (J40; 490) and respiratory
#'   failure (J96; 518.81, 518.83, 518.84). Collapse into the other two later
#'   if wanted.
#'
#' @return Tibble with `icd_vers`, `prefix`, `resp_group`, `resp_icd_cat`,
#'   `description`.
resp_icd_prefixes <- function() {
  tibble::tribble(
    ~icd_vers, ~prefix, ~resp_group,  ~resp_icd_cat,      ~description,
    # Acute upper respiratory infections
    "ICD09",  "460",   "acute_uri",   "infectious",    "acute nasopharyngitis (common cold)",
    "ICD09",  "461",   "acute_uri",   "infectious",    "acute sinusitis",
    "ICD09",  "462",   "acute_uri",   "infectious",    "acute pharyngitis",
    "ICD09",  "463",   "acute_uri",   "infectious",    "acute tonsillitis",
    "ICD09",  "464",   "acute_uri",   "infectious",    "acute laryngitis, tracheitis, croup, epiglottitis",
    "ICD09",  "465",   "acute_uri",   "infectious",    "acute URI, multiple or unspecified sites",
    "ICD10",  "J00",   "acute_uri",   "infectious",    "acute nasopharyngitis (common cold)",
    "ICD10",  "J01",   "acute_uri",   "infectious",    "acute sinusitis",
    "ICD10",  "J02",   "acute_uri",   "infectious",    "acute pharyngitis",
    "ICD10",  "J03",   "acute_uri",   "infectious",    "acute tonsillitis",
    "ICD10",  "J04",   "acute_uri",   "infectious",    "acute laryngitis and tracheitis",
    "ICD10",  "J05",   "acute_uri",   "infectious",    "croup and epiglottitis",
    "ICD10",  "J06",   "acute_uri",   "infectious",    "acute URI, multiple or unspecified sites",
    # Influenza
    "ICD09",  "487",   "influenza",   "infectious",    "influenza",
    "ICD09",  "488",   "influenza",   "infectious",    "influenza due to identified novel viruses",
    "ICD10",  "J09",   "influenza",   "infectious",    "influenza, identified novel influenza A virus",
    "ICD10",  "J10",   "influenza",   "infectious",    "influenza, other identified virus",
    "ICD10",  "J11",   "influenza",   "infectious",    "influenza, unidentified virus",
    # Pneumonia
    "ICD09",  "480",   "pneumonia",   "infectious",    "viral pneumonia",
    "ICD09",  "481",   "pneumonia",   "infectious",    "pneumococcal pneumonia",
    "ICD09",  "482",   "pneumonia",   "infectious",    "other bacterial pneumonia",
    "ICD09",  "483",   "pneumonia",   "infectious",    "pneumonia, other specified organism",
    "ICD09",  "484",   "pneumonia",   "infectious",    "pneumonia in infectious diseases classified elsewhere",
    "ICD09",  "485",   "pneumonia",   "infectious",    "bronchopneumonia, organism unspecified",
    "ICD09",  "486",   "pneumonia",   "infectious",    "pneumonia, organism unspecified",
    "ICD10",  "J12",   "pneumonia",   "infectious",    "viral pneumonia",
    "ICD10",  "J13",   "pneumonia",   "infectious",    "pneumonia due to S. pneumoniae",
    "ICD10",  "J14",   "pneumonia",   "infectious",    "pneumonia due to H. influenzae",
    "ICD10",  "J15",   "pneumonia",   "infectious",    "bacterial pneumonia, not elsewhere classified",
    "ICD10",  "J16",   "pneumonia",   "infectious",    "pneumonia due to other infectious organisms",
    "ICD10",  "J17",   "pneumonia",   "infectious",    "pneumonia in diseases classified elsewhere",
    "ICD10",  "J18",   "pneumonia",   "infectious",    "pneumonia, unspecified organism",
    # Acute lower respiratory infections other than pneumonia
    "ICD09",  "466",   "acute_lri",   "infectious",    "acute bronchitis and bronchiolitis",
    "ICD10",  "J20",   "acute_lri",   "infectious",    "acute bronchitis",
    "ICD10",  "J21",   "acute_lri",   "infectious",    "acute bronchiolitis",
    "ICD10",  "J22",   "acute_lri",   "infectious",    "unspecified acute lower respiratory infection",
    # Cause-unspecified respiratory codes
    "ICD09",  "490",   "bronchitis_nos", "unspecified", "bronchitis, not specified as acute or chronic",
    "ICD10",  "J40",   "bronchitis_nos", "unspecified", "bronchitis, not specified as acute or chronic",
    "ICD09",  "51881", "resp_failure",   "unspecified", "acute respiratory failure",
    "ICD09",  "51883", "resp_failure",   "unspecified", "chronic respiratory failure",
    "ICD09",  "51884", "resp_failure",   "unspecified", "acute and chronic respiratory failure",
    "ICD10",  "J96",   "resp_failure",   "unspecified", "respiratory failure, not elsewhere classified",
    "ICD09",  "7860",  "resp_symptoms",  "unspecified", "dyspnea and respiratory abnormalities (incl. wheezing)",
    "ICD09",  "7861",  "resp_symptoms",  "unspecified", "stridor",
    "ICD09",  "7862",  "resp_symptoms",  "unspecified", "cough",
    "ICD10",  "R05",   "resp_symptoms",  "unspecified", "cough",
    "ICD10",  "R06",   "resp_symptoms",  "unspecified", "abnormalities of breathing (incl. wheezing, dyspnea)",
    # Asthma (ICD-10-CM has no J46; status asthmaticus is J45.x2 / J45.902)
    "ICD09",  "493",   "asthma",      "noninfectious", "asthma",
    "ICD10",  "J45",   "asthma",      "noninfectious", "asthma",
    # Rhinitis
    "ICD09",  "477",   "rhinitis",    "noninfectious", "allergic rhinitis",
    "ICD09",  "472",   "rhinitis",    "noninfectious", "chronic pharyngitis and nasopharyngitis, chronic rhinitis",
    "ICD10",  "J30",   "rhinitis",    "noninfectious", "vasomotor and allergic rhinitis",
    "ICD10",  "J31",   "rhinitis",    "noninfectious", "chronic rhinitis, nasopharyngitis and pharyngitis"
  )
}

#' Regular expression for asthma visits with an acute exacerbation
#'
#' ICD-9: 493.x1 = with status asthmaticus, 493.x2 = with (acute) exacerbation,
#' for 4th digits 0 (extrinsic), 1 (intrinsic), 2 (chronic obstructive) and 9
#' (unspecified). ICD-10-CM: J45.21 / .31 / .41 / .51 (exacerbation),
#' J45.22 / .32 / .42 / .52 (status asthmaticus), J45.901 and J45.902.
#'
#' @return Single regular expression string.
asthma_exacerbation_pattern <- function() {
  "^(493[0129][12]|J45[2345][12]|J4590[12])$"
}

## ===============================================
#' Classification ----
## ===============================================

#' Put diagnosis codes into respiratory groups
#'
#' @param dx_cd Character vector of diagnosis codes (decimal points and case
#'   do not matter).
#' @param prefixes Output of `resp_icd_prefixes()`.
#' @return Tibble with one row per code: `resp_group`, `resp_icd_cat` (NA when the
#'   code is not in the respiratory definition) and `asthma_exacerbation`.
classify_resp_icd <- function(dx_cd, prefixes = resp_icd_prefixes()) {
  code <- toupper(gsub("[^A-Za-z0-9]", "", dx_cd))
  resp_group <- rep(NA_character_, length(code))
  resp_icd_cat <- rep(NA_character_, length(code))

  # Prefixes are mutually exclusive, so the order does not matter
  for (i in seq_len(nrow(prefixes))) {
    hit <- startsWith(code, prefixes$prefix[i])
    hit[is.na(hit)] <- FALSE
    resp_group[hit] <- prefixes$resp_group[i]
    resp_icd_cat[hit] <- prefixes$resp_icd_cat[i]
  }

  tibble::tibble(
    resp_group = resp_group,
    resp_icd_cat = resp_icd_cat,
    asthma_exacerbation = resp_group %in% "asthma" &
      grepl(asthma_exacerbation_pattern(), code)
  )
}
