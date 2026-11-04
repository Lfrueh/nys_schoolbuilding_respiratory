# Plan: school crosswalks for BG x age x school year

Goal: for every 2010 block group (BG) x age x school year (non-NYC NY, school years ending 2005-2020), give four ways to
assign CCD schools, to be joined later to health records (by BG, age, year) and to the BCS building
quality data (via `ncessch`). Age = grade + 5 (age 5 = K, age 17 = grade 12).
Year = school year end (`sch_yr_end`); the calendar-year -> school-year mapping is done downstream.

Draft for review. Nothing here has been run yet.

## Inputs
| What | Source | Notes |
|---|---|---|
| School directory + total enrollment | Education Data Portal, as in `nysed_bcs_2005_2015/02_identify_schools/02_pull_ccd_educationdata.R` | Portal `year` = fall year, so `sch_yr_end = year + 1` |
| Grade-level enrollment | Portal `schools/ccd/enrollment`, `filters = list(grade = ...)` (tested: works) | Gives grade-specific weights, replaces the `gr_*` columns from the old ELSI files |
| District boundaries | 2011+: `tigris::school_districts()` (unified, elementary, secondary). Before: your zips in `data/shape/older_district_shapefiles/` | SY0506 (-> sch_yr_end 2006), SY0708 (2008), TIGER 2009, TIGER 2010. **2005 and 2007 have no file**: use nearest vintage (2006 for 2005; 2007 from 2006 or 2008, to decide), flagged by `boundary_year` |
| BG boundaries | `tigris::block_groups(year = 2010)` | 2010 vintage as required |
| BG population-weighted centroids | Census 2010 `CenPop2010_Mean_BG36.txt` | Same file the old project used |
| SABS attendance boundaries | `data/shape/sabs/SABS_1314.zip` (nationwide, 2013-14; match on NCES IDs) | Only for method D validation |
| Building quality | `nysed_bcs_2005_2015/03_clean_data/data_rds/bcs_building_year.rds` (has `ncessch`) | Joined later; not needed to build crosswalks |

## Script flow (`R/`, helpers in `R/helper_functions/`)
1. `00_pull_ccd.R` - school directory (location, level, charter/BOCES flags) and grade enrollment, 2005-2020, non-NYC.
2. `01_prep_geography.R` - 2010 BGs, centroids, district polygons by year; project to one CRS (UTM 18N).
3. `02_assign_districts.R` - BG x grade x year -> district(s) serving that grade, with % BG area overlap.
4. `03_build_candidates.R` - within each BG x grade x year x district: every school with grade enrollment > 0,
   with distance to the BG centroid. Shared input for all four methods.
5. `04_method_ab_weights.R` - methods A and B (weights).
6. `05_method_c_nearest.R` - method C.
7. `06_validate_sabs.R` + `07_method_d_tuned.R` - build SABS validation subset, tune alpha/beta, assign D.
8. `08_summarize_crosswalks.R` - checks and summary tables (see below).

## District rule
Run per grade, so two kids in the same BG but different ages can land in different districts.
`02_assign_districts.R` keeps **all** districts with >= 1% BG overlap that serve the grade, with
`pct_bg_area` and `is_primary` (max overlap) plus the Excellent/Good/Fair/Poor flag from the old code.
Methods A-D then use the primary district; the overlap rows stay so you can do sensitivity analyses.

## Crosswalk schema (one file per method, parquet partitioned by `sch_yr_end`)
`bg_id, age, grade, sch_yr_end, leaid, ncessch, weight, dist_m, n_schools, match_type, dist_flag`
- `weight` sums to 1 within bg_id x age x sch_yr_end for A and B; it is 1 for C and D.
- A: weight = enrollment_j / sum(enrollment) within district x grade x year (grade-level enrollment).
- B: w_ij = enroll_norm_j^alpha * (1/dist_norm_ij)^beta, normalized per BG (start alpha = beta = 1; also beta = 2).
- C: school with the smallest centroid distance.
- D: argmax of the B-style score, alpha/beta tuned on SABS.
- `match_type = "defacto"` when the district has one school for that grade.

## Summaries
No health records, so instead of cases per BG: schools per BG-age-year, share of defacto matches,
distance distribution, % BG-grade-years by district overlap flag, % with no school found, by year and level.

## Decisions
1. Districts 2005 and 2007: 2005 <- 2006 file, 2007 <- 2008 file; both flagged by `boundary_year`.
2. School universe: drop charters, BOCES, special-act / special-ed schools.
3. School coordinates: use the portal's lat/lon for each year as given.
4. SABS: `data/shape/sabs/SABS_1314.zip` is nationwide; filter to NY and tune method D on that single year (2013-14).
5. Multi-building schools: crosswalk carries only `ncessch`; decided later when joining BCS.
6. Scaffolding: `CLAUDE.md` and `.claude/` copied; old scripts in `R/archive/`; shapefiles under `data/shape/` (gitignored).

## Still to check while building
- LOGRADE/HIGRADE populated for NY in the 2007/2008 district files.
- Whether the portal gives coordinates for every school-year (missing ones will be reported, not filled).

## Status (scripts run so far)
| Script | Output |
|---|---|
| `00_pull_ccd.R` | `data/ccd/` school directory + grade enrollment |
| `01_prep_geography.R` | `data/shape/` BGs + district polygons, `data/geography/` centroids |
| `02_assign_districts.R` | `data/geography/bg_grade_district.rds` (all districts >= 1%, `is_primary`) |
| `03_build_candidates.R` | `data/candidates/` (serving district with fallback, candidate schools, distances) |
| `04_method_ab_weights.R` | `data/crosswalks/A`, `B_a1_b1`, `B_a1_b2` |
| `05_method_c_nearest.R` | `data/crosswalks/C` (ties broken at random) |
| `06_validate_sabs.R`, `07_method_d_tuned.R` | `data/validation/sabs_truth_2014.rds`, `data/crosswalks/D` |
| `08_summarize_crosswalks.R` | `results/data_prep/school_crosswalks/crosswalk_{coverage,agreement,distance}.csv` |
| `00b_pull_ccd_covariates.R` | `data/ccd/ccd_school_covariates.rds` (locale, Title I, lunch, race shares; used only by the EDA) |
| `00c_clean_open_enrollment.R` | `data/ccd/district_open_enrollment.rds` (open_enrollment Y/N + confidence flag per CCD district-year, from `data/district_openenrollment_info.xlsx`) |
| `R/04_run_analysis/03_eda_report.Rmd` | HTML report in `results/analytic/` (needs the encrypted drive for sections 5-9) |
