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

## evaluate truncation times
times <- kidpan_training2$event_time
entry <- kidpan_training2$elapse_dial_time
event <- kidpan_training2$death

covariates <- model.matrix(kidpan_death_model)
covariates[, 1] <- (covariates[, 1] - mean(covariates[, 1])) / sd(covariates[, 1])

library(glmnet)

Z1 <- covariates[, 1:5]

fit_S_D <- survfit(Surv(times - entry, 1 - event) ~ 1)

S_D_summary <- summary(fit_S_D)
S_D_func <- stepfun(x = S_D_summary$time, y = c(1, S_D_summary$surv))

nint <- 500
L2 <- seq(min(entry), max(entry) + 1e-4, length.out = nint + 1)
Lint <- (L2[nint + 1] - L2[1]) / nint
## mid points of the intervals
L1 <- L2[1:nint] + 0.5 * diff(L2)
nL <- length(L1)

Ti_L1j <- outer(times, L1, function(x, y) x - y)
S_D_Ti_L1j <- matrix(S_D_func(Ti_L1j), ncol = nL)

S_D_Ti_Li <- S_D_func(times - entry)
S_D_Ti_Li <- pmax(S_D_Ti_Li, 0.05)
tau <- max(times) + 0.1
rentry <- (tau - entry)[event == 1]
rtimes <- (tau - times)[event == 1]

L_wts <- 1 / S_D_Ti_Li[event == 1]
fit_L <- coxph(Surv(time = rtimes, time2 = rentry, event = rep(1, sum(event))) ~ Z1[event == 1,],
               weights = L_wts)
