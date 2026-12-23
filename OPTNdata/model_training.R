rm(list = ls())
library(dplyr)
library(survival)
library(lubridate)

kidpan_training <- readRDS("OTPNdata/kidpan_training.rds")
# kidpan_test <- readRDS("OTPNdata/kidpan_test.rds")

kidpan_training2 <- kidpan_training %>%
  mutate(event_time = as.numeric((end_date - dialysis_date) / 365.25),
         age_dial_s = (age_dial - mean(age_dial)) / sd(age_dial)) %>%
  filter(!is.na(any_diabetes), 
         !is.na(album_cat),
         !is.na(bmi_cat))

# kidpan_test2 <- kidpan_test %>%
#   mutate(event_time = as.numeric((end_date - dialysis_date) / 365.25),
#          age_dial_s = (age_dial - mean(age_dial)) / sd(age_dial)) %>%
#   filter(!is.na(any_diabetes), 
#          !is.na(album_cat),
#          !is.na(bmi_cat))
## Initial model

kidpan_death_model <- coxph(Surv(elapse_dial_time, event_time, death) ~ age_dial + gender + race_ethnicity +
                              album_cat + bmi_cat + any_diabetes,
                            data = kidpan_training2,
                            model = T, x = T)

saveRDS(kidpan_death_model, "OTPNdata/kidpan_death_model.rds")

