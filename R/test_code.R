library(readxl)
library(here)
library(arrow)
library(data.table)
library(tidyverse)

source('R/helper_functions.R')


# BUILDING QUALITY -----

enrollment_info <- read_excel("data/district_openenrollment_info.xlsx")

include_districts <- enrollment_info %>%
  rename(district_cd = 'District code',
         open_enroll = 'Intra-district') %>%
  filter(open_enroll %in% c("N", "NA_oneschool", "N, but requests allowed ")) %>%
  pull(district_cd)


bq_path <- get_drive_data("school-quality","clean", "imputation","imputed_datasets")
bq <- read_rds(here(bq_path, "upstate_sq_07_19_withbcs_imputed.rds"))[[1]]

#Note this is ignoring central HVAC cause I have to go back and pull that variable
bq <- bq %>%
  mutate(
    cool_condition_bin = ifelse(cool_condition %in% c("E", "S"),1,0),
    cool_bin  = ifelse(cool_condition == "X",0,1),
    heat_condition_bin = ifelse(heat_condition %in% c("E", "S"),1,0),
    ventilation_bin = ifelse(ventilation == "G",1,0),
    moist_bin = ifelse(moist == "G",1,0),
    mold_bin = ifelse(no_mold_wd == "1",1,0),
    vermin_bin = ifelse(no_vermin == "1",1,0),
    intake_bin = ifelse(clean_intake == "1",1,0),
    airhandling_bin = ifelse(airhand_condition %in% c("S", "E"), 1,0),
    airfilter_bin = ifelse(airfilter == "G", 1,0),
    duct_dust_bin = ifelse(duct_dust == "0",1,0),
    spc_adequacy_bin = ifelse(spc_adequacy == "G",1,0)
  ) %>%
  mutate(
    bq_index = rowSums(across(ends_with("_bin")), na.rm = TRUE)
  )

bq <- bq %>%
  mutate(year = as.numeric(year)) 


bq2 <- bq %>% filter(year %in% c(2007,2010,2015)) %>% 
  mutate(year = ifelse(year == 2007, 2005, year))

bq2 %>%
  ggplot() + geom_histogram(aes(x = bq_index)) + 
  facet_wrap(~as.character(year))



bqsums <- as.data.frame(table(bq2$year, bq2$bq_index))

# HEALTH OUTCOMES -----
acute_uri <- c("J00", "J01", "J02","J03","J04","J05","J06",
               "460","461","462","463","464","465")
acute_lri <- c("J20","J21","J22","466")
rhinitis <- c("J30","J31","476","477")
asthma <- c("J45", "493")
asthma_exac <- c("J4521","J4531","J4541","J4551",
                 "J4522","J4532","J4542","J4552",
                 "49302","49312","49322","49392",
                 "49301","49311","49321","49391")
flu_pneumonia <- c("J09",paste0("J", seq(10,18,1)),
                   paste0("48", seq(0,8,1)))
any_acute_respiratory <- c(acute_uri, acute_lri, flu_pneumonia)
outcomes <- c("asthma", "any_acute_respiratory", "rhinitis")


encrypted <- get_drive_data(root="encrypted")
health_ds <- here(encrypted, "lf-dissertation-data", "cco")


# Get data ----------------------------------------------------------------
#let's do just asthma for right now
health <- as.data.table(
  open_dataset(health_ds) %>%
    filter(year > 2006 & nyc == 0 & case ==1) %>%
    collect()
) %>%
  filter(str_detect(dx_cd, "^J45") | str_detect(dx_cd, "^493")) %>%
  select(bg_id, case, year, age)

bq_long <- bq %>%
  select(beds_cd:grade_list, dist_name:bq_index, -level, -em_missings, -hs_missings, -em_include, -hs_include) %>%
  distinct() %>%
  mutate(grade = str_split(grade_list, ",")) %>%
  unnest(grade) %>%
  mutate(grade = as.numeric(grade))


health_sq_crosswalk <- open_dataset(get_drive_data("school-assignment",
                                                   "clean",
                                                   "school_bg_join")) %>%
  collect() %>%
  filter(dplyr::between(year, 2007, 2019)) %>%
  select(-school_name) %>%
  left_join(., bq_long, by = c("beds_cd", "year", "grade", "district_cd")) %>%
  as.data.table()


# join health data to bq
health_bq <- health %>%
  mutate(grade = as.numeric(age)-5) %>%
  left_join(., health_sq_crosswalk, by = c("bg_id", "year", "grade"))

health_school <- health_bq %>%
  filter(!is.na(total_enrolled)) %>%
  group_by(beds_cd, year) %>%
  mutate(asthma = sum(case),
            enrolled = max(total_enrolled,na.rm = TRUE),
            bq_index = max(bq_index))

health_school <- health_school %>%
  mutate(bq_cat = case_when(
    bq_index >= 10 ~ "High",
    bq_index >=8 & bq_index < 10 ~ "Medium",
    bq_index < 8 ~ "Low"
  ),
  asthma_rate = asthma/enrolled)


cor(health_school$bq_index, health_school$asthma_rate)

model <- aov(asthma_rate ~ bq_cat, data = health_school)
summary(model) 

test <- health_school %>%
  group_by(bq_cat) %>%
  summarize(mean_asthma_rate = mean(asthma_rate),
            sd = sd(asthma_rate))

library(geepack)
library(sandwich)
library(lmtest)
mod <- geeglm(asthma ~ bq_index + bq_index*needs_index + offset(log(enrolled)),
       family = poisson, id = beds_cd,
       corstr = "exchangeable", data = health_school)


#something wrong with the data here

clustered_vcov <- vcovCL(mod, cluster = ~district_cd)

mod |>
  tbl_regression(
    tidy_fun = \(x, ...) broom::tidy(coeftest(x, vcov = clustered_vcov), ...) |>
      mutate(
        estimate  = exp(estimate),
        conf.low  = exp(conf.low),
        conf.high = exp(conf.high)
      )
  )




library(lme4)
library(gtsummary)

mod2 <- glmer(asthma ~ bq_index + needs_index + offset(log(enrolled)) +
        (1 | beds_cd),
      family = 'poisson', data = health_school)

summary(mod2)

mod2 %>% tbl_regression(exponentiate = TRUE)

mod3 <- glmer(asthma ~ bq_cat + offset(log(enrolled)) +
                (1 | beds_cd),
              family = 'poisson', data = health_school)

mod3 %>% tbl_regression(exponentiate = TRUE)
