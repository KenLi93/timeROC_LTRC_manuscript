rm(list = ls())

library(ggsurvfit)
library(dplyr)
library(lubridate)
library(gtsummary)
library(xtable)
library(survival)
training_dat <- readRDS("OTPNdata/kidpan_training.rds") %>% mutate(group = "training")
test_dat <- readRDS("OTPNdata/kidpan_test.rds") %>% mutate(group = "test")

all_dat <- bind_rows(training_dat, test_dat) %>%
  mutate(group = factor(group, level = c("training", "test")),
         time_to_death = ifelse(death == 1, end_time, NA))

summary_table <- all_dat %>%
  select(group, gender, race_ethnicity, age_dial, elapse_dial_time,
         death, time_to_death, bmi_cat, album_cat, any_diabetes) %>%
  tbl_summary(by = group,
              label = list(gender = "Gender",
                           race_ethnicity = "Race/ethnicity",
                           age_dial = "Age at dialysis initiation", 
                           elapse_dial_time = "Time to waitlist registration",
                           death = "Death by 12/1/2019", 
                           time_to_death = "Time to death", 
                           bmi_cat = "BMI", 
                           album_cat = "Serum Albumin Level", 
                           any_diabetes = "Diabetes"))

summary_xtable <- xtable(as.data.frame(summary_table))
print(summary_xtable, include.rownames = F)

kidpan_death_model <- readRDS("OTPNdata/kidpan_death_model.rds")

reg_table <- tbl_regression(kidpan_death_model,
                            label = list(gender = "Gender",
                                         race_ethnicity = "Race/ethnicity",
                                         age_dial = "Age at dialysis initiation", 
                                         elapse_dial_time = "Time to waitlist registration",
                                         death = "Death by 12/1/2019", 
                                         time_to_death = "Time to death", 
                                         bmi_cat = "BMI", 
                                         album_cat = "Serum Albumin Level", 
                                         any_diabetes = "Diabetes"),
                            estimate_fun = function(x) format(round(x, 3), nsmall = 3),
                            pvalue_fun = function(pp) {
                              ifelse(pp < 0.001, "<0.001", format(round(pp, 3), nsmall = 3))
                            })

reg_xtable <- xtable(as.data.frame(reg_table))
print(reg_xtable, include.rownames = F)
