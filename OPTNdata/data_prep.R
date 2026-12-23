rm(list = ls())
library(dplyr)
library(data.table)
library(lubridate)
setwd("~/timeROC_manuscript")
source("OTPNdata/kidpan_data_format.R")
kidpan_data <- fread("OTPNdata/Kidney_ Pancreas_ Kidney-Pancreas/KIDPAN_DATA.DAT",
                     col.names = kidpan_colnames,
                     header = F,
                     sep = "\t",
                     #colClasses = kidpan_type,
                     na.strings = ".")

## included in the waitlist and received a transplant
kidpan_pop1 <- kidpan_data %>%
  rename_with(tolower) %>%
  filter(!is.na(wl_id_code), 
         !is.na(dialysis_date),
         on_dialysis == "Y") %>% ## remove two one patients who died on the day or before being put of the waitlist
  mutate(dialysis_date = as.Date(dialysis_date, "%m/%d/%Y"),
         init_date = as.Date(init_date, "%m/%d/%Y"),
         composite_death_date = as.Date(composite_death_date, "%m/%d/%Y")) %>%
  filter(composite_death_date > init_date | is.na(composite_death_date)) %>%
  mutate(elapse_dial_time = as.numeric((init_date - dialysis_date) / 365.25),
         age_dial = init_age - elapse_dial_time) %>%
  filter(elapse_dial_time <= 2,
         elapse_dial_time >= 0,
         age_dial >= 60,
         age_dial <= 75,
         init_date >= as.Date("2010-09-01"),
         init_date <= as.Date("2012-08-31"))

kidpan_pop2 <- kidpan_pop1 %>%
  mutate(censor_date = as.Date("2019-12-01"),
         end_date = pmin(composite_death_date, censor_date, na.rm = T)) %>%
  select(wl_id_code, dialysis_date, init_date, composite_death_date,
         censor_date, end_date,
         elapse_dial_time, age_dial,
         gender, ethcat, init_bmi_calc,
         diab, tot_serum_album) %>%
  mutate(end_time = as.numeric((end_date - dialysis_date) / 365.25),
         death = as.numeric(!is.na(composite_death_date) & composite_death_date <= censor_date),
         bmi_cat = case_when(init_bmi_calc < 18.5 ~ "Underweight",
                             init_bmi_calc < 25 ~ "Healthy weight",
                             init_bmi_calc < 30 ~ "Overweight",
                             init_bmi_calc >= 30 ~ "Obese",
                             .default = NA),
         bmi_cat = factor(bmi_cat, 
                          levels = c("Healthy weight", "Underweight", "Overweight", "Obese")),
         race_ethnicity = case_when(ethcat == 1 ~ "Non-Hispanic White",
                                    ethcat == 2 ~ "Non-Hispanic Black",
                                    ethcat == 4 ~ "Hispanic/Latino",
                                    .default = "Others or Unknown"),
         race_ethnicity = factor(race_ethnicity,
                                 levels = c("Non-Hispanic White", "Non-Hispanic Black",
                                            "Hispanic/Latino", "Others or Unknown")),
         album_cat = case_when(tot_serum_album < 3.5 ~ "Low albumin",
                               tot_serum_album <= 5.5 ~ "Normal albumin",
                               tot_serum_album > 5.5 ~ "High albumin"),
         album_cat = factor(album_cat, 
                            levels = c("Normal albumin", "Low albumin", "High albumin")),
         any_diabetes = case_when(diab %in% c(2:5) ~ 1,
                                  diab == 1 ~ 0,
                                  .default = NA)) %>%
  as_tibble() %>%
  filter(!is.na(any_diabetes), 
         !is.na(album_cat),
         !is.na(bmi_cat))


## training/validation split, stratified by event status by the end of follow-up
set.seed(2026)

death_id <- which(kidpan_pop2$death == 1)
alive_id <- which(kidpan_pop2$death != 1)
training_id <- sample(x = 1:nrow(kidpan_pop2),
                      size = ceiling(0.70 * nrow(kidpan_pop2)),
                      replace = F)
test_id <- setdiff(1:nrow(kidpan_pop2), training_id)

kidpan_training <- kidpan_pop2[training_id,]
kidpan_test <- kidpan_pop2[test_id,]

saveRDS(kidpan_pop2, "OTPNdata/kidpan_data.rds")
saveRDS(kidpan_training, "OTPNdata/kidpan_training.rds")
saveRDS(kidpan_test, "OTPNdata/kidpan_test.rds")



## The following predictors were included in the first model that we considered
## (denoted as Model A): 
## age at the start of dialysis (years): age_dial
## gender (male vs. female): gender
## race (Black, Asian, Other vs. White): ethcat
## 1: non-Hispanic white
## 2: non-Hispanic black,
## 4: hispanic
## 5: Asian non-hispanic
## body mass index (obese, overweight, underweight vs. normal): init_bmi_calc
## diabetes (diabetes of any type vs. no diabetes): diab
# Not Reported	DIABTY	N	Null or Missing
# No	DIABTY	N	1
# Type I	DIABTY	N	2
# Type II	DIABTY	N	3
# Type Other	DIABTY	N	4
# Type Unknown	DIABTY	N	5
# Diabetes Status Unknown	DIABTY	N	998
# Unknown	DIABTY	N	**OTHER**
## serum albumin level (g/dL): total serum albumin 
## In a second model (Model B), we included all of the predictors in Model A plus a functional status variable (worst two status categories vs. other status categories).