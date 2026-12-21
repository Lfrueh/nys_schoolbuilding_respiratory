# Methods: building the school-age respiratory visit dataset

*Draft methods text, written from `R/01_prep_health_data/` (scripts 01-04) and
`R/00_helper_functions/resp_icd.R`. Items in [brackets] are things the code
does not record (numbers to fill in from the script output, or details to
confirm); see "To confirm" at the end.*

## Data source

We used the New York State Statewide Planning and Research Cooperative System
(SPARCS) for 2005-2019, which records every hospital inpatient stay and
hospital-based outpatient visit in the state. The outpatient file we received
contains emergency department (ED) claims only (claim type `clm_type_cd` = "E"
on every record in every year; ambulatory surgery and other outpatient claims
are not in it), so outpatient records are ED visits. The processing keeps only
ED claims as a safeguard. We used the inpatient and outpatient files separately
and combined them at the end. Each record carries
the patient's unique identifier (`upide`), admission date, age in years,
diagnosis codes (ICD-9-CM for visits through September 2015 and ICD-10-CM
from October 2015 on, with the version recorded for each code), and the census
block group of the patient's residence, which SPARCS geocodes [source of
geocoding: confirm].

## Selecting visits

All steps were run separately for the inpatient and outpatient files of each
year.

1. **Primary diagnosis, non-newborn.** We kept only the primary diagnosis of
   each record (`dx_type_cd` = "PR") and excluded newborn records
   (`newborn_ind` = 0). Each visit was given a visit identifier made of the
   patient identifier and the admission date.
2. **Malformed rows.** Some raw rows were misaligned (for example embedded
   commas or broken lines). Instead of dropping them, we read the files so that
   such rows were set aside, and added back those that met the criteria above
   and had a block group identifier, skipping any already present. The
   remaining misaligned rows without a block group could not be linked to
   exposure and were not used.
3. **One record per visit.** Within each file, records sharing a visit
   identifier (the same patient on the same admission date) were collapsed to
   one record, keeping the first. The records that differed did so only in
   procedure or payer information, which we did not use.
4. **Geocoded, diagnosed, and in the study period.** We kept records with a
   block group identifier and a diagnosis code, admitted from 1 January 2005
   (the first year with exposure data) through 31 December 2019.
5. **School age.** We kept patients aged 5 through 17 years at the visit
   (kindergarten through 12th grade age; age 5 corresponds to kindergarten in
   the school assignment crosswalks). The inpatient and outpatient files were
   then stacked, with an indicator of patient type. Inpatient stays admitted
   through the emergency department can appear in both files, and are not
   removed at this stage [confirm whether this matters for the final counts].

The resulting dataset contains all school-age visits (any diagnosis) with the
labels described below; respiratory visits are the visits with a respiratory
label.

## Defining respiratory visits

We defined respiratory visits from the primary diagnosis code. A visit was
classified by the beginning of its diagnosis code (ICD-9-CM and ICD-10-CM
codes, stored without the decimal point): a visit belongs to a diagnosis group
when its code starts with a listed prefix (for example, "J45" includes all
J45.xx codes, and "4660" all 466.0x codes). The prefixes are mutually
exclusive, and codes absent from the published code lists are still classified
if they start with a listed prefix. Visits whose primary diagnosis is not in
the respiratory definition have no respiratory label.

Each respiratory visit is assigned to one of nine diagnosis groups and, in
turn, to one of three categories:

| Category | Diagnosis group | ICD-9-CM | ICD-10-CM |
|---|---|---|---|
| Infectious | Acute upper respiratory infection | 460-465 | J00-J06 |
| | Influenza | 487, 488 | J09-J11 |
| | Pneumonia | 480-486 | J12-J18 |
| | Acute lower respiratory infection (other than pneumonia) | 466 | J20-J22 |
| Non-infectious | Asthma | 493 | J45 |
| | Rhinitis (allergic and chronic) | 472, 477 | J30, J31 |
| Unspecified cause | Bronchitis, not specified as acute or chronic | 490 | J40 |
| | Respiratory failure | 518.81, 518.83, 518.84 | J96 |
| | Respiratory symptoms (cough, wheezing, dyspnea, other abnormal breathing) | 786.0-786.2 | R05, R06 |

The "unspecified" category holds respiratory codes that do not say whether the
cause is an infection. Asthma visits were further flagged as **acute
exacerbations** when the code indicated status asthmaticus or acute
exacerbation: ICD-9-CM 493.x1 and 493.x2 (for fourth digits 0, 1, 2 and 9), and
ICD-10-CM J45.21, .22, .31, .32, .41, .42, .51, .52, .901 and .902. For
analyses that grouped outcomes, "other infections" combined influenza, acute
lower respiratory infection, pneumonia and unspecified bronchitis. The
complete list of codes is in the supplement (`respiratory_icd_codes.csv`).

All visits were also labeled with a broad chapter-level category based on a
hand-made mapping of ICD chapters to categories; this label is not used to
define respiratory visits.

## Checks

We confirmed that every code prefix matched real codes in the ICD-9-CM (from
the `icd.data` package) and ICD-10-CM (2025 CMS hierarchy) code lists; listed
codes within the respiratory chapters (ICD-9-CM 460-519, ICD-10-CM J00-J99)
that were left out of the definition, with how often they occur among
inpatient primary diagnoses; and checked codes seen in SPARCS but missing from
the code lists. We verified that visit counts were present for every year,
that every respiratory group appeared in both ICD versions, and that ages and
admission dates were within the study limits.

## Resulting sample

[Fill in from the console output of `04_create_schoolage_dataset.R`: number of
school-age visits, and respiratory visits by category and diagnosis group,
overall and by year. Later exclusions (non-valid block group identifiers, New
York City residence, missing exposure) are documented separately in
`results/analytic/exclusions.txt`.]

## To confirm

- **Geocoding.** Who assigned the block group (SPARCS, or the data provider),
  and with what vintage of census boundaries.
- **Outpatient file contents.** Checked: `clm_type_cd` is "E" on every row of
  the processed outpatient file (counts by year), so it is ED only.
- **Duplicates across files.** Step 5 notes that inpatient stays admitted
  through the emergency department can be in both files. The deduplication was
  done within each file only, so such a stay would appear once as an inpatient
  and once as an ED visit. We analyze ED visits and inpatient stays separately
  and say so in the manuscript. The inpatient file's `emerg_admit_ind` ("Y" =
  admitted through the ED) flags these stays if they ever need to be separated.
- **Broad symptom codes.** ICD-9-CM 786.0 includes more than dyspnea and
  wheezing (for example 786.01 hyperventilation, 786.03 apnea, 786.04
  Cheyne-Stokes respiration); these fall in "respiratory symptoms".
