library(tidyverse)
library(arrow)
library(here)
library(readxl)
library(icd.data) # ICD code descriptions
library(touch) # converting ICD9 to 10

###############################################################################
#
# Purpose of this code:
# To create a database that relates ICD-09 and ICD-10 codes 
# (from inpatient and outpatient databases) to broad diagnostic categories.
# These broad diagnostic categories will be used to stratify overall analyses.
#
# Note that some of this will be done manually, for any codes that the icd 
# package does not recognize. 
###############################################################################


# Define File Paths ------------
folder_path <- here("data-preparation", "health-data", "icd_categories")
clean_path <- here("data", "health")


# Get ICD Code Descriptions from R Packages ---------
icd9 <- icd9cm_hierarchy %>%
  mutate(across(everything(), as.character)) %>%
  mutate(icd_vers = "ICD09") %>%
  select(icd_vers, code, three_digit, short_desc, long_desc, major, chapter, sub_chapter) %>%
  rename(dx_cd = code) %>%
  mutate_all(str_squish) #Removes any trailing blank spaces

icd10 <- read_csv(here(folder_path, "data", "icd10_diagnosis_hierarchy_2025.csv")) %>%
  mutate(across(everything(), as.character),
         icd_vers = "ICD10") %>%
  select(icd_vers, category, category_desc, description, chapter_desc, section_desc, icd10_code,
         category_desc) %>%
  rename(three_digit = category, short_desc = category_desc, long_desc = description,
         chapter = chapter_desc, sub_chapter = section_desc, dx_cd = icd10_code) %>%
  mutate(dx_cd = str_remove(dx_cd, "\\."),
         chapter = str_remove(chapter, "\\s*\\([^\\)]*\\)")) %>%
  mutate_all(str_squish)


icds <- bind_rows(icd9, icd10)

write_rds(icds, here(folder_path, "data", "icd_codes.rds"))

chapters <- icds %>% group_by(icd_vers) %>% select(icd_vers, chapter) %>% distinct()

write_csv(chapters, here(folder_path, "data", "icd_chapters.csv"))

# I manually mapped chapters of relevance--anything more granular and a different
# method should be used.

chapter_names <- read_excel(here(folder_path, "icd_categories.xlsx")) %>%
  mutate(chapter = tolower(chapter)) %>%
  select(-codes) %>%
  mutate_all(str_squish)

icd_named <- icds %>%
  select(icd_vers, dx_cd, chapter) %>%
  mutate(chapter = tolower(chapter)) %>%
  mutate_all(str_squish) %>%
  left_join(chapter_names, by = c("icd_vers", "chapter"))

write_rds(icd_named, here(clean_path, "icd_categories.rds"))


# Old code --- this ended up being really messy and not one-to-one. 
# Saving for later if I want to re-visit since this is technically more official for 
# converting dx versions.

# Map ICD09 to ICD10 and back
## Get dx codes 
# icd9codes <- icd9 %>% pull(dx_cd)
# icd10codes <- icd10 %>% pull(dx_cd)
# 
# 
# # Map
# icdmap9 <- icd_map(icd9codes, from = 9, to = 10, method = "multi-stage",
#                       nomatch = NA)
# 
# icd9_to_10 <- data.frame(
#   icd9 = icd9codes,
#   icd10 = icdmap9
# ) %>%
#   separate_rows(icd10, sep = ",")
# 
# 
# # Create primary ICD dataset 
# icd_all <- icd9 %>%
#   select(dx_cd) %>%
#   left_join(icd9_to_10, by = c("dx_cd"="icd9")) %>%
#   left_join(icd10, by = c("icd10"="dx_cd")) %>%
#   rename(icd9 = dx_cd) %>%
#   select(-icd_vers) %>%
#   mutate(chapter_index = as.integer(factor(chapter)))
# 
# 
# 
# write_rds(icd_all, here(clean_path, "icd_categories.rds"))
# 
# write_parquet (icd_all, here(clean_path, "parquet", "icd_categories.parquet"))
