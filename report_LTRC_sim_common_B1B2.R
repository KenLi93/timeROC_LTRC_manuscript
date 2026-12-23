rm(list = ls())
library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyr)

library(xtable)

# n <- 5000    # sample size per replicate
# nrep <- 4
nrep <- 50    # number of replicates
B_boot <- 1000    # bootstrap draws per replicate for CI
# nrep <- 5    # number of replicates
# B_boot <- 5    # bootstrap draws per replicate for CI
# number of cores for mclapply
n.cores <- ifelse(Sys.info()["sysname"] == "Windows", 1,
                  max(1, detectCores() - 1))

param_grid <- expand.grid(n = c(300, 2500),
                          t_scenario = 1:2,
                          l_scenario = 1:3,
                          Lmax = c(2, 5),
                          base_seed = seq(0, 39 * nrep, by = nrep))




## obtain the true AUC
big_N <- 1e6

set.seed(999)
T_min <- 0.1
Z <- cbind(runif(big_N, -1, 1), runif(big_N, -1, 1))

## Distribution of survival time
## generate scenario 1: correct specifying model for T 


Ttrue_dat <- cbind(rweibull(big_N, 2, scale = 2 * exp(-(1 * Z[, 1] + 0.5 * Z[, 2]) / 2)),
                   rweibull(big_N, 2, scale = 2 * exp(-(2 * (Z[, 1] - 0.33) * as.integer(Z[, 1] > 0.33) + 
                                                          1 * (Z[, 1] + 0.33) * as.integer(Z[, 1] < -0.33) + 0.2 * Z[, 2]) / 2)))

trueAUC_dat <- expand.grid(tstar = c(1.0, 1.6, 2.3), t_scenario = 1:2, trueAUC = NA)

## Scenario 1
marker <- Z[, 1]

for (ii in 1:nrow(trueAUC_dat)) {
  tt <- trueAUC_dat$t_scenario[ii]
  tstar <- trueAUC_dat$tstar[ii]
  
  Ttrue <- Ttrue_dat[, tt]
  cases <- which(Ttrue <= tstar)
  controls <- which(Ttrue >  tstar)
  trueAUC_dat$trueAUC[ii] <- mean(
    sample(marker[cases], big_N, replace = TRUE) >
      sample(marker[controls], big_N, replace = TRUE)
  )
}



all_results <- vector("list", nrow(param_grid))

for (i in 1:nrow(param_grid)) {
  #for (i in 1:48) {
  print(i)
  n <- param_grid$n[i]
  t_scenario <- param_grid$t_scenario[i]
  l_scenario <- param_grid$l_scenario[i]
  Lmax <- param_grid$Lmax[i]
  base_seed <- param_grid$base_seed[i]
  
  res_all <- readRDS(file = sprintf("results_B1B2/LTRC_common_results_n_%s_t_scenario_%s_l_scenario_%s_lmax_%s_seed_%s.rds", 
                                    n, t_scenario, l_scenario, Lmax, base_seed)) 
  res_est_cov <-  res_all %>%
    lapply(function(xx) {
      if (class(xx)[1] == "try-error") return(NULL)
      xdat <- as.data.frame(t(xx))
      xdat$tstar <- c(1.0, 1.6, 2.3)
      xdat$n <- n
      xdat$t_scenario <- t_scenario
      xdat$l_scenario <- l_scenario
      xdat$Lmax <- Lmax
      xdat1 <- left_join(xdat, trueAUC_dat, by = c("tstar", "t_scenario"))
      
      xdat1$ipw_rc_uncond_cover <- as.numeric(xdat1$ipw_rc_uncond_ci_lb < xdat1$trueAUC &
                                                xdat1$ipw_rc_uncond_ci_ub > xdat1$trueAUC)
      
      xdat1$ipw_rc_cond_cover <- as.numeric(xdat1$ipw_rc_cond_ci_lb < xdat1$trueAUC &
                                              xdat1$ipw_rc_cond_ci_ub > xdat1$trueAUC)
      
      xdat1$ipw_ltrc_b1_v1_cover <- as.numeric(xdat1$ipw_ltrc_b1_v1_ci_lb < xdat1$trueAUC &
                                                 xdat1$ipw_ltrc_b1_v1_ci_ub > xdat1$trueAUC)
      
      xdat1$ipw_ltrc_b2_v1_cover <- as.numeric(xdat1$ipw_ltrc_b2_v1_ci_lb < xdat1$trueAUC &
                                                 xdat1$ipw_ltrc_b2_v1_ci_ub > xdat1$trueAUC)
      
      # xdat1$ipw_ltrc_b2_v12_cover <- as.numeric(xdat1$ipw_ltrc_b2_v12_ci_lb < xdat1$trueAUC &
      #                                   xdat1$ipw_ltrc_b2_v12_ci_ub > xdat1$trueAUC)
      # 
      xdat1$ipw_ltrc_b1_v2_cover <- as.numeric(xdat1$ipw_ltrc_b1_v2_ci_lb < xdat1$trueAUC &
                                                 xdat1$ipw_ltrc_b1_v2_ci_ub > xdat1$trueAUC)
      
      xdat1$ipw_ltrc_b2_v2_cover <- as.numeric(xdat1$ipw_ltrc_b2_v2_ci_lb < xdat1$trueAUC &
                                                 xdat1$ipw_ltrc_b2_v2_ci_ub > xdat1$trueAUC)
      
      # xdat1$ipw_ltrc_b2_v22_cover <- as.numeric(xdat1$ipw_ltrc_b2_v22_ci_lb < xdat1$trueAUC &
      #                                    xdat1$ipw_ltrc_b2_v22_ci_ub > xdat1$trueAUC)
      # 
      xdat1$linp_ltrc_b1_cover <- as.numeric(xdat1$linp_ltrc_b1_ci_lb < xdat1$trueAUC &
                                               xdat1$linp_ltrc_b1_ci_ub > xdat1$trueAUC)
      
      xdat1$reg_ltrc_b2_cover <- as.numeric(xdat1$reg_ltrc_b2_ci_lb < xdat1$trueAUC &
                                              xdat1$reg_ltrc_b2_ci_ub > xdat1$trueAUC)
      
      
      
      
      xdat_est <- xdat1 %>% 
        select(ipw_rc_uncond, ipw_rc_cond, ipw_ltrc_b1_v1, ipw_ltrc_b2_v1, #ipw_ltrc_b2_v12, 
               ipw_ltrc_b1_v2, ipw_ltrc_b2_v2, #ipw_ltrc_b2_v22, 
               linp_ltrc_b1, reg_ltrc_b2,
               trueAUC, n, t_scenario, l_scenario, Lmax, tstar) %>%
        pivot_longer(cols = c("ipw_rc_uncond", "ipw_rc_cond", "ipw_ltrc_b1_v1", "ipw_ltrc_b2_v1", #"ipw_ltrc_b2_v12",
                              "ipw_ltrc_b1_v2", "ipw_ltrc_b2_v2", #"ipw_ltrc_b2_v22",
                              "linp_ltrc_b1", "reg_ltrc_b2"),
                     names_to = "method",
                     values_to = "estimate")
      
      
      xdat_cover <- xdat1 %>% 
        select(ipw_rc_uncond_cover, ipw_rc_cond_cover, ipw_ltrc_b1_v1_cover, ipw_ltrc_b2_v1_cover, 
               #ipw_ltrc_b2_v12_cover, 
               ipw_ltrc_b1_v2_cover, ipw_ltrc_b2_v2_cover, #ipw_ltrc_b2_v22_cover, 
               linp_ltrc_b1_cover, reg_ltrc_b2_cover, 
               trueAUC, t_scenario, l_scenario, Lmax, tstar) %>%
        pivot_longer(cols = c("ipw_rc_uncond_cover", "ipw_rc_cond_cover", "ipw_ltrc_b1_v1_cover", "ipw_ltrc_b2_v1_cover", 
                              #"ipw_ltrc_b2_v12_cover", 
                              "ipw_ltrc_b1_v2_cover", "ipw_ltrc_b2_v2_cover", #"ipw_ltrc_b2_v22_cover", 
                              "linp_ltrc_b1_cover", "reg_ltrc_b2_cover"),
                     names_to = "method",
                     values_to = "cover")
      
      xdat_events <- xdat1 %>% 
        select(n_enter, nrisk, n_cevents, n_allevents, prop_sample,
               trueAUC, t_scenario, l_scenario, Lmax, tstar) 
      
      xdat_out <- xdat_est %>%
        mutate(cover = xdat_cover$cover) %>%
        left_join(xdat_events, by = join_by(trueAUC, t_scenario, l_scenario, Lmax, tstar))
      
      xdat_out
    }) %>% bind_rows()
  
  all_results[[i]] <- res_est_cov
  
}

all_results_df <- bind_rows(all_results)

###############
## Summarize ##
###############

get_median_IQR <- function(x, digits = 0) {
  xmed <- format(round(median(x), digits = digits), nsmall = digits)
  x1st <- format(round(quantile(x, 0.25), digits = digits), nsmall = digits)
  x3rd <- format(round(quantile(x, 0.75), digits = digits), nsmall = digits)
  
  sprintf("%s (%s, %s)", xmed, x1st, x3rd)
}

for (lmax in c(2, 5)) {
  summary_tab <- all_results_df %>%
    filter(Lmax == lmax) %>%
    group_by(t_scenario, l_scenario, n, method, tstar) %>%
    dplyr::summarize(summary_nenter = get_median_IQR(n_enter),
                     summary_nrisk = get_median_IQR(nrisk),
                     summary_cevents = get_median_IQR(n_cevents),
                     summary_allevents = get_median_IQR(n_allevents),
                     summary_prop_sample = get_median_IQR(prop_sample, digits = 3),
                     Bias = format(round(mean(estimate - trueAUC, na.rm = T), 3), nsmall = 3),
                     SE = format(round(sd(estimate, na.rm = T), 3), nsmall = 3),
                     SQRT_MSE = format(round(sqrt(mean((estimate - trueAUC) ^ 2, na.rm = T)), 3), nsmall = 3),
                     Coverage = format(round(mean(cover, na.rm = T), 3) * 100, nsmall = 1))  %>%
    mutate(method = factor(method,
                           levels = c("ipw_rc_uncond", "ipw_rc_cond", "ipw_ltrc_b1_v1", "ipw_ltrc_b2_v1", "ipw_ltrc_b1_v2", 
                                      "ipw_ltrc_b2_v2", "linp_ltrc_b1", "reg_ltrc_b2"),
                           labels = c("ipw_rc_uncond", "ipw_rc_cond", "ipw_ltrc_b1_v1", "ipw_ltrc_b2_v1", "ipw_ltrc_b1_v2", 
                                      "ipw_ltrc_b2_v2", "linp_ltrc_b1", "reg_ltrc_b2"))) %>%
    arrange(t_scenario, l_scenario, tstar, n, method) %>%
    ungroup() %>%
    left_join(trueAUC_dat) %>%
    select(t_scenario, l_scenario, tstar, n, method, summary_nenter, summary_nrisk, summary_cevents,
           summary_allevents, summary_prop_sample, Bias, SE, SQRT_MSE, Coverage, trueAUC)
  
  write.csv(summary_tab, sprintf("tables/LTRC_sim_common_B1B2_summary_Lmax_%s.csv", lmax), row.names = F)
  saveRDS(summary_tab, sprintf("tables/LTRC_sim_common_B1B2_summary_Lmax_%s.rds", lmax))
  
  summary_tab$t_scenario <- paste0("T", summary_tab$t_scenario)
  summary_tab$l_scenario <- paste0("L", summary_tab$l_scenario)
  summary_tab_bias <- summary_tab %>%
    select(t_scenario, l_scenario, tstar, n,
           summary_nrisk, summary_cevents, method,
           Bias) %>%
    pivot_wider(names_from = method, values_from = Bias,
                names_prefix = "bias_") %>%
    arrange(t_scenario, l_scenario, tstar, n)
  
  summary_tab_se <- summary_tab %>%
    select(t_scenario, l_scenario, tstar, n,method,
           SE) %>%
    pivot_wider(names_from = method, values_from = SE,
                names_prefix = "se_") %>%
    arrange(t_scenario, l_scenario, tstar, n) %>%
    select(se_ipw_rc_uncond:se_reg_ltrc_b2)
  
  summary_tab_coverage <- summary_tab %>%
    select(t_scenario, l_scenario, tstar, n, method,
           Coverage) %>%
    pivot_wider(names_from = method, values_from = Coverage,
                names_prefix = "coverage_") %>%
    arrange(t_scenario, l_scenario, tstar, n) %>%
    select(coverage_ipw_rc_uncond:coverage_reg_ltrc_b2)
  
  
  final_summary0 <- summary_tab %>%
    select(t_scenario, l_scenario, tstar, n,
           trueAUC,
           summary_allevents, summary_nenter, 
           summary_nrisk, summary_cevents, summary_prop_sample) %>%
    unique()
  
  final_summary_xtab0 <- final_summary0 %>%
    xtable(digits = c(0, 0, 0, 1, 0, 3,  1, 1, 1, 1, 1))
  
  
  print(final_summary_xtab0, include.rownames = F, 
        file = sprintf("tables/LTRC_sim_common_B1B2_summary0_Lmax_%s_latex.tex", lmax))
  
  
  
  final_summary1 <- summary_tab_bias %>% 
    bind_cols(summary_tab_se) %>%
    bind_cols(summary_tab_coverage) %>%
    select(t_scenario, l_scenario, tstar, n,
           bias_ipw_rc_uncond, se_ipw_rc_uncond, coverage_ipw_rc_uncond,
           bias_ipw_rc_cond, se_ipw_rc_cond, coverage_ipw_rc_cond,
           
           bias_linp_ltrc_b1, se_linp_ltrc_b1, coverage_linp_ltrc_b1,
           bias_reg_ltrc_b2, se_reg_ltrc_b2, coverage_reg_ltrc_b2,
           
    )
  
  final_summary_xtab1 <- final_summary1 %>%
    xtable(digits = c(0, 0, 0, 1, 0,
                      rep(3, 12)))
  
  
  print(final_summary_xtab1, include.rownames = F, 
        file = sprintf("tables/LTRC_sim_common_B1B2_summary1_Lmax_%s_latex.tex", lmax))
  
  
  
  
  final_summary2 <- summary_tab_bias %>% 
    bind_cols(summary_tab_se) %>%
    bind_cols(summary_tab_coverage) %>%
    select(t_scenario, l_scenario, tstar, n,
           
           bias_ipw_ltrc_b1_v1, se_ipw_ltrc_b1_v1, coverage_ipw_ltrc_b1_v1,
           bias_ipw_ltrc_b2_v1, se_ipw_ltrc_b2_v1, coverage_ipw_ltrc_b2_v1,
           
           bias_ipw_ltrc_b1_v2, se_ipw_ltrc_b1_v2, coverage_ipw_ltrc_b1_v2,
           bias_ipw_ltrc_b2_v2, se_ipw_ltrc_b2_v2, coverage_ipw_ltrc_b2_v2
    )
  
  final_summary_xtab2 <- final_summary2 %>%
    xtable(digits = c(0, 0, 0, 1, 0, 
                      rep(3, 12)))
  
  
  print(final_summary_xtab2, include.rownames = F, 
        file = sprintf("tables/LTRC_sim_common_B1B2_summary2_Lmax_%s_latex.tex", lmax))
  
}
