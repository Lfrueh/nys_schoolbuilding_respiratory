# PM2.5 and respiratory visits in school-age children: effect modification by school building conditions

Time-stratified case-crossover study of ambient PM2.5 and respiratory emergency
department (ED) visits and hospitalizations of school-age (5-17) children living
outside New York City, New York State, 2005-2019. The question is whether the
PM2.5 association differs by the condition of the child's (assigned) school
building (moisture, ventilation, air intake, year built), from the NYSED Building
Condition Survey (BCS).

- **Design:** conditional logistic regression (`survival::clogit`, Efron ties) on matched
  sets: each case day vs the other days of the same month, year and weekday in the
  same block group. Standard errors are robust, clustered by county.
- **Exposure:** daily block-group PM2.5, distributed lag over lags 0-6 (linear
  exposure-response, natural spline lag-response, `dlnm`), adjusted for mean
  temperature (natural spline x natural spline). Rate ratio per 5 ug/m3.
- **Effect modifier:** building conditions of the school assigned to each case's
  block group x age x school year (method D, tuned distance/enrollment weights).
  Interaction = ratio of rate ratios (condition present vs absent).
- **Methods text** (drafts): `documentation/methods_health_data.md`,
  `documentation/methods_school_assignment.md`.

## What cannot be shared

The person-level SPARCS data, and everything derived from it, live on an encrypted
drive and are not in this repository. Scripts marked **[drive]** below need it
mounted. Scripts marked **[CSV]** only read result files in `results/` and can be
rerun by anyone with this repository.

## Setup

1. **R 4.5.x** and these packages: `arrow`, `config`, `data.table`, `dlnm`,
   `dplyr`, `educationdata`, `flextable`, `ggh4x`, `ggplot2`, `ggtext`, `here`,
   `icd.data`, `lubridate`, `officer`, `patchwork`, `purrr`, `readr`, `readxl`,
   `rlang`, `scales`, `sf`, `stringr`, `survival`, `tibble`, `tidyr`, `tidyverse`,
   `tigris`. (A lockfile with `renv` will be added at the end of the project.)
2. **`config.yml`** (project root) holds the path of the encrypted drive for each
   operating system (`base_paths$encrypted`) and the SPARCS folder
   (`project_subpaths$secure`). `sparcs_path()` in `R/00_helper_functions/sparcs_paths.R`
   builds every drive path from it; no script hard-codes one. Edit `config.yml` if
   the drive is mounted somewhere else.
3. **Inputs from outside this repository**
   - The encrypted drive: raw SPARCS inpatient and outpatient files
     (`prepare-CCO-dataset/data/01_raw/`), raw daily block-group exposures
     (`.../01_raw/environmental_exposures/predictions.parquet`) and the
     intermediate datasets this project writes (`lf-dissertation-data/`).
   - Two outputs of the **`nysed_bcs_extraction`** project, copied into `data/bcs/`
     (this project does not read from that project's folder): `bcs_building_year.rds`
     (`03_clean_data/data_rds/`) and `building_school_links.rds`
     (`02_identify_schools/data_rds/`).
   - Downloads: school directory, enrollment and covariates (CCD) and district
     child poverty (SAIPE) through the Education Data Portal (script 00, needs
     internet); block groups and centroids (`tigris`, Census); older school
     district shapefiles in `data/shape/older_district_shapefiles/`; the 2013-14
     School Attendance Boundary Survey (SABS) unzipped in
     `data/shape/sabs/SABS_1314/`.

## Run order

Scripts are numbered within each folder. The folders run in this order; the school
data (`03_prep_school_data`) do not depend on the health data and can be run any
time before `04_run_analysis/01`.

### `R/01_prep_health_data/` (SPARCS to a school-age visit dataset) **[drive]**

| Script | What it does |
|---|---|
| `01_process_data_prdx.R` | Keep primary diagnoses and non-newborns; recover misaligned rows |
| `02_deduplicate_prdx_data.R` | One record per patient and admit date; outpatient file restricted to ED claims (`clm_type_cd` "E") |
| `03_build_icd_categories.R` | ICD lookup tables and the respiratory outcome groups (no drive needed) |
| `04_create_schoolage_dataset.R` | Ages 5-17, 2005-2019, with diagnosis labels; stacks inpatient and ED |
| `05_export_icd_supplement.R` | ICD code list for the supplement (no drive needed) |

### `R/02_assign_exposures/` **[drive]**

| Script | What it does |
|---|---|
| `01_create_lagged_exposures.R` | Daily PM2.5, temperature, heat index in readable units with lags 0-14 |
| `02_create_cco_dataset.R` | Case and control days of the time-stratified case-crossover |

### `R/03_prep_school_data/` (assigning schools to block groups; no health data)

| Script | What it does |
|---|---|
| `00_get_federal_school_data.R` | CCD schools, enrollment, covariates; SAIPE district poverty (internet) |
| `00c_clean_open_enrollment.R` | District open enrollment (Y/N) |
| `01_prep_geography.R` | Block groups, centroids, district polygons |
| `02_assign_districts.R` | Block group x grade x year to serving district(s) |
| `03_build_candidates.R` | Candidate schools and distances |
| `04_method_ab_weights.R` | Methods A and B (weights across candidate schools) |
| `05_method_c_nearest.R` | Method C (nearest school; seeded tie-break) |
| `06_validate_sabs.R` | SABS attendance zones as the validation truth |
| `07_method_d_tuned.R` | Method D (primary; distance weight tuned on SABS; seeded tie-break) |
| `08_summarize_crosswalks.R` | Checks and comparison of the four methods |
| `09_create_final_analytic_variables.R` | Building-condition values per block group x age x school year, by method |
| `10_plot_assignment_summaries.R` | Plots of match confidence |

### `R/04_run_analysis/`

| Script | What it does | Needs |
|---|---|---|
| `01_build_analytic_dataset.R` | Join exposures and building conditions to the case-crossover rows; drop matched sets with missing exposure or building data; writes `results/analytic/exclusions.txt`. Rebuilds all years by default; delete old `*_pre_exclusions` folders on the drive first | [drive] |
| `02_descriptives.R` | Table 1, prevalence of conditions, exposure summaries, supplemental figures; the ACS public-school share of children (needs a Census API key the first time; skipped if its output exists) | [drive] |
| `03_model_building.R` | Choose and save the exposure and temperature model (`results/analytic/model_building/pm25_final_spec.rds`) | [drive] |
| `04_main_effects.R` | PM2.5 main effect by visit type, age band, diagnosis | [drive] |
| `05_effect_modification.R` | Ratio of rate ratios by building condition (`table2_main_and_em.csv` is the combined main and interaction table) | [drive] |
| `06_stratified.R` | Main effect and effect modification within diagnosis, age band and school level, locale and district poverty strata (open enrollment is a sensitivity analysis in 07) | [drive] |
| `07_sensitivity.R` | Sensitivity scenarios (assignment method, match confidence, months, periods, weekdays, lags, clustering, model form) | [drive] |
| `08_effect_modification_adjusted.R` | Interaction adjusted for locale and district poverty | [drive] |
| `10_format_tables.R` | Word tables | [CSV] |
| `11_make_forest_plots.R` | Forest and lag-response plots, manuscript figures | [CSV] |
| `12_make_sensitivity_plots.R` | Sensitivity forest plots | [CSV] |
| `14_excess_rates.R` | Excess respiratory visits per 100,000 children per school year for a 5 µg/m³ increase in PM2.5, overall and by combined moisture and ventilation condition; Census child counts give the denominators (needs a Census API key the first time). Run after 02, 04 and 05 | [CSV] |
| `13_collect_outputs.R` | Copies the manuscript and supplement tables and figures into `results/manuscript/` and `results/supplement/` under their manuscript names (reads `documentation/output_map.csv`) | [CSV] |

**One model, defined once.** `03_model_building.R` saves the final specification;
scripts 04-09 load it (`load_model_spec("pm25")`) and fit it with the helpers in
`R/00_helper_functions/` (`model_building.R`, `effect_modification.R`,
`analysis_run.R`). Change the model in 03 and rerun 04-07, not in each script.
Shared settings (visit types, age bands) are in `analysis_run.R`.

## Outputs mapped to the manuscript

`13_collect_outputs.R` copies each item below into `results/manuscript/` or
`results/supplement/` under its manuscript name. The mapping lives in
`documentation/output_map.csv`; edit that file (not the script) if the manuscript is
renumbered. Everything else in `results/analytic/` and `results/data_prep/` is saved
supporting output (CSVs behind the tables and figures, model building, other plots) and
is not mapped.

### Main text

| Item | Made by | Source file (in `results/`) | Collected as |
|---|---|---|---|
| Table 1 | 10_format_tables.R | `tables/table1_cases.docx` | `Table1.docx` |
| Table 2 | 10_format_tables.R | `tables/table2_conditions_by_school_traits.docx` | `Table2.docx` |
| Table 3 | 10_format_tables.R | `tables/table3_pm25_main_effects.docx` | `Table3.docx` |
| Figure 1 | drawn by hand (draw.io) | `figures/exposure_assessment_flowchart.drawio` | `Figure1.drawio` |
| Figure 1 counts | 01_build_analytic_dataset.R | `analytic/exclusions.txt` | `Figure1_exclusion_counts.txt` |
| Figure 2 | 11_make_forest_plots.R | `figures/figure1_effect_modification.png` | `Figure2.png` |
| Figure 3 | 11_make_forest_plots.R | `figures/figure2_ratio_by_diagnosis.png` | `Figure3.png` |

### Supplement

Tables S1-S5 (building condition variables, record exclusions, scoring, score
contributions, building-to-school matching) are made by the `nysed_bcs_2005_2015`
project, not this one.

| Item | Made by | Source file (in `results/`) | Collected as |
|---|---|---|---|
| Table S1 | nysed_bcs_2005_2015 project | - | - |
| Table S2 | nysed_bcs_2005_2015 project | - | - |
| Table S3 | nysed_bcs_2005_2015 project | - | - |
| Table S4 | nysed_bcs_2005_2015 project | - | - |
| Table S5 | nysed_bcs_2005_2015 project | - | - |
| Table S6 | 10_format_tables.R | `tables/supp_table_match_confidence.docx` | `TableS6.docx` |
| Table S7 | 10_format_tables.R | `tables/supp_table_outcome_definitions.docx` | `TableS7.docx` |
| Table S7 (codes, CSV) | 01_prep_health_data/05_export_icd_supplement.R | `data_prep/health/respiratory_icd_codes.csv` | `TableS7_icd_codes.csv` |
| Table S8 | 10_format_tables.R | `tables/supp_table_effect_modification.docx` | `TableS8.docx` |
| Table S9 | 10_format_tables.R | `tables/supp_table_effect_modification_adjusted.docx` | `TableS9.docx` |
| Table S10 | 10_format_tables.R | `tables/supp_table_figure2_ratio_by_diagnosis.docx` | `TableS10.docx` |
| Table S11 | 14_excess_rates.R | `tables/supp_table_excess_rates.docx` | `TableS11.docx` |
| Figure S1 | 03_prep_school_data/10_plot_assignment_summaries.R | `data_prep/school_crosswalks/max_district_overlap_hist.png` | `FigureS1.png` |
| Figure S2 | 03_prep_school_data/10_plot_assignment_summaries.R | `data_prep/school_crosswalks/n_candidates_by_locale_grade.png` | `FigureS2.png` |
| Figure S3 | 03_prep_school_data/07_method_d_tuned.R | `data_prep/school_crosswalks/method_d_beta_agreement.png` | `FigureS3.png` |
| Figure S4 | 02_descriptives.R | `analytic/descriptives/supp_dx_by_age_n.png` | `FigureS4.png` |
| Figure S5 | 02_descriptives.R | `analytic/descriptives/supp_dx_share_by_year.png` | `FigureS5.png` |
| Figure S6 | 02_descriptives.R | `analytic/descriptives/exposure_pm25_by_year_month.png` | `FigureS6.png` |
| Figure S7 | 02_descriptives.R | `analytic/descriptives/supp_pm_school_vs_home_scatter.png` | `FigureS7.png` |
| Figure S8 | 02_descriptives.R | `analytic/descriptives/supp_pm_school_vs_home_difference.png` | `FigureS8.png` |
| Figure S9 | 02_descriptives.R | `analytic/descriptives/conditions_correlation.png` | `FigureS9.png` |
| Figure S10 | 11_make_forest_plots.R | `figures/supp_figure_ratio_by_age.png` | `FigureS10.png` |
| Figure S11 | 11_make_forest_plots.R | `figures/supp_figure_ratio_by_locale.png` | `FigureS11.png` |
| Figure S12 | 11_make_forest_plots.R | `figures/supp_figure_ratio_by_poverty.png` | `FigureS12.png` |
| Figure S13 | 12_make_sensitivity_plots.R | `analytic/sensitivity/sensitivity_main_effects.png` | `FigureS13.png` |
| Figure S14 | 12_make_sensitivity_plots.R | `analytic/sensitivity/sensitivity_ratio_of_rrs_one_or_more_moisture_related_faults.png` | `FigureS14.png` |
| Figure S15 | 12_make_sensitivity_plots.R | `analytic/sensitivity/sensitivity_ratio_of_rrs_one_or_more_ventilation_related_faults.png` | `FigureS15.png` |
| Figure S16 | 12_make_sensitivity_plots.R | `analytic/sensitivity/sensitivity_method_a_ratio_of_rrs.png` | `FigureS16.png` |

## Data availability

- **Not shareable:** the person-level SPARCS inpatient and ED records (New York State
  Department of Health, obtained under a data use agreement) and every file derived from
  them at the person or case-day level. They stay on the encrypted drive. Scripts marked
  **[drive]** cannot be run without access to it.
- **Shared here:** all code, the school assignment crosswalks and building condition
  values (no health data), and aggregated results (counts and model estimates in
  `results/`).
- **Public inputs:** NYSED Building Condition Survey (via the `nysed_bcs_2005_2015`
  project), Common Core of Data and SAIPE (Education Data Portal), ACS (Census API),
  block groups and boundaries (TIGER/`tigris`), School Attendance Boundary Survey 2013-14.
- **Environmental data not shared:** the daily block-group PM2.5 and temperature
  estimates stay on the encrypted drive and are not published here or in any archive.
  Only summaries of them appear in `results/` (distributions by year and month, and
  model estimates).
- **Large derived files** (`data/crosswalks`, `data/analytic_vars`, `data/candidates`):
  not stored in the repository; available on request.
- Small cell counts in shared results follow the data use agreement. [Confirm the
  suppression rule used before posting.]

## Folders

- `R/` code (`00_helper_functions/` shared functions; numbered folders by stage). Scripts
  are run one at a time in the order above; there is no wrapper script.
- `data/` inputs and intermediate objects that contain no health data (crosswalks, CCD,
  geography, building-condition values). Large shapefiles and the large derived files
  (crosswalks, analytic variables, candidates) are not tracked; the derived files are
  available on request.
- `results/manuscript/`, `results/supplement/` the tables and figures as numbered in the
  manuscript (made by `13_collect_outputs.R`; safe to delete and remake).
- `results/analytic/`, `results/data_prep/` supporting output (counts and model
  estimates, no individual data), by stage; `results/tables/` and `results/figures/` are
  where scripts 10 and 11 write before collection.
- `documentation/` methods drafts and `output_map.csv`.
- `archive/` (not tracked) old and superseded scripts and result files.
