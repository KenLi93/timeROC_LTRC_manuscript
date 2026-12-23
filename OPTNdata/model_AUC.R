rm(list = ls())
library(dplyr)
library(survival)
library(lubridate)
library(parallel)
source("OPTNdata/functions_timeROC_A1A2.R")
source("helper_ltrc.R")

n.cores <- ifelse(Sys.info()["sysname"] == "Windows", 1,
                  max(1, detectCores() - 1))

kidpan_test <- readRDS("OPTNdata/kidpan_test.rds")
kidpan_death_model <- readRDS("OPTNdata/kidpan_death_model.rds")

kidpan_test2 <- kidpan_test %>%
  mutate(event_time = as.numeric((end_date - dialysis_date) / 365.25),
         age_dial_s = (age_dial - mean(age_dial)) / sd(age_dial)) %>%
  filter(!is.na(any_diabetes),
         !is.na(album_cat),
         !is.na(bmi_cat))


## at risk table
km_death <- survfit(Surv(elapse_dial_time, event_time, death) ~ 1,
     data = kidpan_test2)

with(kidpan_test2, km_ltrc_ly(time = event_time, event = death, entry = elapse_dial_time))

summary(km_death, times = seq(0, 10, 0.5))

covariates <- model.matrix(kidpan_death_model$formula, data = kidpan_test2)[, -1]

Z1 <- covariates[, 1:5]
Z2 <- matrix(rep(1, nrow(kidpan_test2)), ncol = 1)

entry <- kidpan_test2$elapse_dial_time
times <- kidpan_test2$event_time
event <- kidpan_test2$death
marker <- predict(kidpan_death_model, newdata = kidpan_test2, type = "lp")

out_times <- seq(1, 9, 1)

ipw_rc_uncond_result <- try(auc_ipw_rc_uncond(out_times, times, marker, event, entry), silent = T)


ipw_ltrc_a1_v1_result <- try(auc_ipw_ltrc_a1_v1(out_times, times, marker, event, entry, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)
ipw_ltrc_a2_v1_result <- try(auc_ipw_ltrc_a2_v1(out_times, times, marker, event, entry, Z1, Z2, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

ipw_ltrc_a1_v2_result <- try(auc_ipw_ltrc_a1_v2(out_times, times, marker, event, entry, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)
ipw_ltrc_a2_v2_result <- try(auc_ipw_ltrc_a2_v2(out_times, times, marker, event, entry, Z1, Z2, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

linp_ltrc_a1_result <- try(auc_linp_ltrc_a1(out_times, times, marker, event, entry, cc = 1, gamm = 0.25), silent = T)
reg_ltrc_a2_result <- try(auc_reg_ltrc_a2(out_times, times, marker, event, entry, covariates, cc = 1, gamm = 0.25), silent = T)

save(ipw_rc_uncond_result, 
     ipw_ltrc_a1_v1_result, ipw_ltrc_a2_v1_result,
     ipw_ltrc_a1_v2_result, ipw_ltrc_a2_v2_result,
     linp_ltrc_a1_result, reg_ltrc_a2_result,
     file = "OPTNdata/kidpan_AUC_results.RData")

set.seed(2026)

B_boot <- 1000
ci_results <- bootstrap_ci(out_times, times, marker, event, entry, Z1, Z2, covariates, B = B_boot,
                           t.min = 0.05, cc = 1, gamm = 0.25, percentile = T)

save(ipw_rc_uncond_result, 
     ipw_ltrc_a1_v1_result, ipw_ltrc_a2_v1_result,
     ipw_ltrc_a1_v2_result, ipw_ltrc_a2_v2_result,
     linp_ltrc_a1_result, reg_ltrc_a2_result,
     ci_results,
     file = "OPTNdata/kidpan_AUC_results_full.RData")