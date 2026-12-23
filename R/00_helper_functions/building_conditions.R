#' Building conditions as effect modifiers: names, order and derived flags
#'
#' One place for the list of conditions, so every analysis, table and plot uses
#' the same names in the same order. The conditions come from the BCS (built in
#' bq_link.R); this file adds three derived flags:
#'   vent_defect_any: at least one ventilation system defect (blocked air
#'     intakes, dampers not working, debris in air ducts, debris in air intakes;
#'     count_ventilation_faults >= 1)
#'   moisture_any: any of mold / water damage, poor moisture rating, any water
#'     intrusion
#'   ventilation_any: any of air intake hazard, poor ventilation rating, any
#'     ventilation system defect
#' Moisture conditions come first, then ventilation, each group in the order of
#' BC_ORDER. Counts (0, 1, 2+) are modelled as ordinal, not binary.
#' Needs no libraries (everything is namespaced).
#' ================================================

## ===============================================
#' Names and order ----
## ===============================================

# Columns read from the BCS data (all but vent_defect_any and the two combined flags)
BC_BASE_BINARY <- c("mold_water_damage", "moisture_poor", "water_intrusion_any",
                    "intake_hazard_any", "ventilation_poor_adj")
BC_COUNTS <- c("count_water_intrusion", "count_ventilation_faults")
BC_RAW <- c(BC_BASE_BINARY, BC_COUNTS)

# Binary modifiers in display order (moisture, then ventilation); the combined
# flag ends its group. Counts sit between the last single item and the combined flag.
BC_BINARY <- c("mold_water_damage", "moisture_poor", "water_intrusion_any", "moisture_any",
               "intake_hazard_any", "ventilation_poor_adj", "vent_defect_any", "ventilation_any")
# Everything in display order (tables and forest plots)
BC_ORDER <- c("mold_water_damage", "moisture_poor", "water_intrusion_any",
              "count_water_intrusion", "moisture_any",
              "intake_hazard_any", "ventilation_poor_adj", "vent_defect_any",
              "count_ventilation_faults", "ventilation_any")
# Binary modifiers used in the stratified analyses
BC_STRATA <- c("moisture_any", "ventilation_any")
# The single binary conditions (no combined flags), table order
BC_SPECIFIC <- setdiff(BC_BINARY, BC_STRATA)

# Components of the combined flags
BC_MOISTURE_PARTS <- c("mold_water_damage", "moisture_poor", "water_intrusion_any")
BC_VENT_PARTS <- c("intake_hazard_any", "ventilation_poor_adj", "vent_defect_any")

# Labels. The count labels get ": 2+ vs 0" added in plots; BC_LABELS_TABLE spells
# out the levels for tables.
BC_LABELS <- c(
  mold_water_damage = "Mold or water damage",
  moisture_poor = "Poor moisture rating",
  water_intrusion_any = "Any water intrusion",
  count_water_intrusion = "Water intrusion issues",
  moisture_any = "One or more moisture-related faults",
  intake_hazard_any = "Air intake hazard",
  ventilation_poor_adj = "Poor ventilation rating",
  vent_defect_any = "Any ventilation system issue",
  count_ventilation_faults = "Ventilation system issues",
  ventilation_any = "One or more ventilation-related faults"
)
BC_LABELS_TABLE <- replace(
  BC_LABELS, c("count_water_intrusion", "count_ventilation_faults"),
  paste0(BC_LABELS[c("count_water_intrusion", "count_ventilation_faults")], " (0, 1, 2+)"))

# Footnote text defining the combined flags and the defect count
BC_NOTE <- paste0(
  "One or more moisture-related faults: mold or water damage, poor moisture rating or any ",
  "water intrusion. Ventilation system issues: blocked air intakes, dampers not ",
  "working, debris in air ducts, debris in air intakes. One or more ventilation-related ",
  "faults: air intake hazard, poor ventilation rating or any ventilation system issue.")

## ===============================================
#' Derived flags ----
## ===============================================

# add_condition_flags() ----
# Expects the raw conditions as "<name>__<method>" columns (as the analyses
# build them), or plain "<name>" columns when `method` is NULL (cell-level data). Cuts the five binary conditions to 0/1 (a school with several
# buildings has a floor-area share; "present" at >= cut), and adds
# vent_defect_any, moisture_any and ventilation_any (all "__<method>", 0/1).
# The counts stay as they are. Missing stays missing: a combined flag is missing
# only when no component is 1 and at least one is missing.
# `filled`: also derive "_filled" flags for the new columns (1 when any
# component was carried over from another survey wave), for the observed-values
# sensitivity scenario. Needs the "<name>_filled__<method>" columns.
add_condition_flags <- function(dat, method, cut = 0.5, filled = FALSE) {
  col <- \(x) if (is.null(method)) x else paste0(x, "__", method)
  for (v in BC_BASE_BINARY) dat[[col(v)]] <- as.integer(dat[[col(v)]] >= cut)
  dat[[col("vent_defect_any")]] <- as.integer(dat[[col("count_ventilation_faults")]] >= cut)
  any_of_parts <- \(d, parts) {
    m <- as.matrix(d[col(parts)])
    out <- as.integer(rowSums(m == 1, na.rm = FALSE) > 0)
    # a missing part only matters when no other part is 1
    out[is.na(out) & rowSums(m == 1, na.rm = TRUE) > 0] <- 1L
    out
  }
  dat[[col("moisture_any")]] <- any_of_parts(dat, BC_MOISTURE_PARTS)
  dat[[col("ventilation_any")]] <- any_of_parts(dat, BC_VENT_PARTS)
  if (filled) {
    f <- \(x) if (is.null(method)) paste0(x, "_filled") else paste0(x, "_filled__", method)
    dat[[f("vent_defect_any")]] <- dat[[f("count_ventilation_faults")]]
    dat[[f("moisture_any")]] <- as.integer(rowSums(as.matrix(dat[f(BC_MOISTURE_PARTS)]) == 1) > 0)
    dat[[f("ventilation_any")]] <- as.integer(rowSums(as.matrix(dat[f(c("intake_hazard_any",
      "ventilation_poor_adj", "count_ventilation_faults"))]) == 1) > 0)
  }
  dat
}
