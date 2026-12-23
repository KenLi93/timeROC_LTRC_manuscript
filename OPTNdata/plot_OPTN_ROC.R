rm(list = ls())
library(dplyr)
library(survival)
library(lubridate)
library(parallel)
library(RColorBrewer)
source("OPTNdata/functions_timeROC_curves_A1A2.R")
source("helper_ltrc.R")

n.cores <- ifelse(Sys.info()["sysname"] == "Windows", 1,
                  max(1, detectCores() - 1))
mycols <- brewer.pal(8, "Dark2")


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

out_times <- 1:9

ipw_rc_uncond_result <- try(roc_ipw_rc_uncond(out_times, times, marker, event, entry), silent = T)

ipw_rc_uncond_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "RC-IPW"), ipw_rc_uncond_result[[tt]]$roc_curve)
}) %>% bind_rows

ipw_ltrc_a1_v1_result <- try(roc_ipw_ltrc_a1_v1(out_times, times, marker, event, entry, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

ipw_ltrc_a1_v1_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "IPW-1"), ipw_ltrc_a1_v1_result[[tt]]$roc_curve)
}) %>% bind_rows


ipw_ltrc_a2_v1_result <- try(roc_ipw_ltrc_a2_v1(out_times, times, marker, event, entry, Z1, Z2, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

ipw_ltrc_a2_v1_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "CIPW-1"), ipw_ltrc_a2_v1_result[[tt]]$roc_curve)
}) %>% bind_rows

ipw_ltrc_a1_v2_result <- try(roc_ipw_ltrc_a1_v2(out_times, times, marker, event, entry, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

ipw_ltrc_a1_v2_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "IPW-2"), ipw_ltrc_a1_v2_result[[tt]]$roc_curve)
}) %>% bind_rows

ipw_ltrc_a2_v2_result <- try(roc_ipw_ltrc_a2_v2(out_times, times, marker, event, entry, Z1, Z2, t.min = 0.05, cc = 1, gamm = 0.25), silent = T)

ipw_ltrc_a2_v2_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "CIPW-2"), ipw_ltrc_a2_v2_result[[tt]]$roc_curve)
}) %>% bind_rows

linp_ltrc_a1_result <- try(roc_linp_ltrc_a1(out_times, times, marker, event, entry, cc = 1, gamm = 0.25), silent = T)

linp_ltrc_a1_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "Li-NP"), linp_ltrc_a1_result[[tt]]$roc_curve)
}) %>% bind_rows

reg_ltrc_a2_result <- try(roc_reg_ltrc_a2(out_times, times, marker, event, entry, Z2 = covariates, cc = 1, gamm = 0.25), silent = T)

reg_ltrc_a2_roc_curves <- lapply(out_times, function(tt) {
  cbind(data.frame(time = tt, method = "REG-based"), reg_ltrc_a2_result[[tt]]$roc_curve)
}) %>% bind_rows


all_roc_curves <- bind_rows(ipw_rc_uncond_roc_curves, ipw_ltrc_a1_v1_roc_curves,
                            ipw_ltrc_a2_v1_roc_curves, ipw_ltrc_a1_v2_roc_curves,
                            ipw_ltrc_a2_v2_roc_curves, linp_ltrc_a1_roc_curves,
                            reg_ltrc_a2_roc_curves) %>%
  mutate(method = factor(method,
                         levels = c("RC-IPW", "IPW-1", "CIPW-1",
                                    "IPW-2", "CIPW-2", "Li-NP", "REG-based"))) 


for (tt in 1:9) {
  roc_curves_tt <- all_roc_curves %>% 
    filter(time == tt) %>% 
    arrange(method, specificity, desc(sensitivity)) %>%
    group_by(method) %>%
    mutate(next_sensitivity = lead(sensitivity), 
           next_specificity = lead(specificity))
    
  roc_plot <- ggplot(data = roc_curves_tt, aes(x = 1 - specificity, y = sensitivity,
                                               xend = 1 - next_specificity, yend = next_sensitivity)) +
    geom_segment(linewidth = 1.2) +
    facet_wrap(~method, nrow = 3, ncol = 3) +
    xlab("1 - Specificity") + ylab("Sensitivity") +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    scale_x_continuous(breaks = seq(0, 1, 0.2)) +
    theme_pubr() +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 1) +
    theme(legend.title = element_blank(),
          legend.position = "right",
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
          panel.grid.major.y = element_line(),
          panel.grid.minor.y = element_line(),
          axis.title = element_text(size = 16),
          axis.text = element_text(size = 14),
          legend.text = element_text(size = 14))
  
  ggsave(filename = paste0("OPTNdata/roc_plots_times_", tt, ".png"), 
         width = 7, height = 5, plot = roc_plot, dpi = 720)
  
}
