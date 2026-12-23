#' Collect the manuscript and supplement tables and figures into two folders under
#' their manuscript names (Table1.docx, FigureS10.png, ...). Reads the mapping in
#' documentation/output_map.csv; edit that file (not this script) when the manuscript
#' is renumbered. Items made outside this project have no source file and are skipped.
#' Run after 10, 11, 12 and 14 (and after 02 and the data prep scripts have made their files).
#' Output: results/manuscript/ and results/supplement/ (copies, safe to delete and remake)
#' ================================================

## ===============================================
#' Setup ----
## ===============================================

library(dplyr)
library(readr)
library(here)

RESULTS <- here("results")

## ===============================================
#' Imports ----
## ===============================================

output_map <- read_csv(here("documentation", "output_map.csv"), show_col_types = FALSE)

## ===============================================
#' Copy ----
## ===============================================

# One folder per `where`, emptied first so a renamed or dropped item does not leave an
# old copy behind (these folders only ever hold copies)
for (w in unique(output_map$where)) {
  out <- file.path(RESULTS, w)
  if (dir.exists(out)) unlink(list.files(out, full.names = TRUE), recursive = TRUE)
  dir.create(out, showWarnings = FALSE)
}

to_copy <- output_map |>
  filter(!is.na(source_file), !is.na(copy_as)) |>
  mutate(from = file.path(RESULTS, source_file),
         to = file.path(RESULTS, where, copy_as),
         found = file.exists(from))

invisible(file.copy(to_copy$from[to_copy$found], to_copy$to[to_copy$found], overwrite = TRUE))

# Figures also come as PDF next to the PNG for some plots; keep that copy too
pdf_from <- sub("\\.png$", ".pdf", to_copy$from)
pdf_to <- sub("\\.png$", ".pdf", to_copy$to)
has_pdf <- to_copy$found & grepl("\\.png$", to_copy$from) & file.exists(pdf_from)
invisible(file.copy(pdf_from[has_pdf], pdf_to[has_pdf], overwrite = TRUE))

## ===============================================
#' Checks ----
## ===============================================

# A missing file means the script that makes it has not been run (or the map is wrong)
missing <- filter(to_copy, !found)
if (nrow(missing) > 0) {
  warning("Not found (run its script, or fix documentation/output_map.csv):\n",
          paste0("  ", missing$item, ": ", missing$source_file, collapse = "\n"),
          call. = FALSE)
}
external <- filter(output_map, is.na(source_file) | is.na(copy_as))
message(sum(to_copy$found), " files copied; ", nrow(external),
        " items made outside this project: ", paste(external$item, collapse = ", "))
