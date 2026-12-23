rm(list = ls())
library(dplyr)
library(tidyr)
library(survival)
library(ggplot2)
library(mgcv)
library(splines)
library(xtable)
library(ggpubr)
library(tidyverse)

load("OPTNdata/kidpan_AUC_results_full.RData")
out.times <- seq(1, 9, 1)
boot_ci_dat <- lapply(ci_results, function(xx) {
  data.frame(times = out.times, auc = xx)
}) %>% bind_rows %>%
  mutate(method = rep(c("RC-IPW", "RC-CIPW", "IPW-1", "CIPW-1",
                        "IPW-2", "CIPW-2", "Li-NP", "REG-based"), each = 2 * length(out.times)),
         lb_ub = rep(rep(c("LB", "UB"), each = length(out.times)), 8)) %>%
  pivot_wider(names_from = lb_ub, values_from = auc, names_prefix = "AUC_") %>%
  filter(method != "RC-CIPW")


est_dat <- data.frame(est = c(ipw_rc_uncond_result, 
                              ipw_ltrc_a1_v1_result, ipw_ltrc_a2_v1_result,
                              ipw_ltrc_a1_v2_result, ipw_ltrc_a2_v2_result,
                              linp_ltrc_a1_result, reg_ltrc_a2_result),
                      times = rep(out.times, 7),
                      method = rep(c("RC-IPW", "IPW-1", "CIPW-1",
                                     "IPW-2", "CIPW-2", "Li-NP", "REG-based"), 
                                   each = length(out.times)))

res_dat <- left_join(est_dat, boot_ci_dat) %>%
  mutate(method = factor(method,
                         levels = c("RC-IPW", "IPW-1", "CIPW-1",
                                    "IPW-2", "CIPW-2", "Li-NP", "REG-based"))) 

# auc_plot <- ggplot(data = res_dat, aes(x = times, y = est, ymin = AUC_LB, ymax = AUC_UB, fill = method)) +
#   geom_point(aes(col = method), size = 2) +
#   geom_line(aes(col = method), linewidth = 1.2) +
#   geom_ribbon(aes(col = method), alpha = 0.1, linetype = 2) +
#   xlab("Time (years)") + ylab("AUC(t)") +
#   ylim(0, 0.8) +
#   theme_pubr() +
#   theme(legend.title = element_blank(),
#         legend.position = "right",
#         panel.grid.major.y = element_line(),
#         panel.grid.minor.y = element_line(),
#         axis.title = element_text(size = 16),
#         axis.text = element_text(size = 14),
#         legend.text = element_text(size = 14))


auc_plot <- ggplot(data = res_dat, aes(x = times, y = est, ymin = AUC_LB, ymax = AUC_UB)) +
  geom_point(size = 2) +
  geom_line(linewidth = 1.2) +
  geom_ribbon(alpha = 0.4, linetype = 2) +
  facet_wrap(~method, nrow = 3, ncol = 3) +
  xlab("Time (years)") + ylab("AUC(t)") +
  ylim(0, 0.8) +
  scale_x_continuous(breaks = c(1, 3, 5, 7, 9)) +
  theme_pubr() +
  theme(legend.title = element_blank(),
        legend.position = "right",
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
        panel.grid.major.y = element_line(),
        panel.grid.minor.y = element_line(),
        axis.title = element_text(size = 16),
        axis.text = element_text(size = 14),
        legend.text = element_text(size = 14))

ggsave(filename = "OPTNdata/auc_plots.png", 
       width = 7, height = 5, plot = auc_plot, dpi = 720)
