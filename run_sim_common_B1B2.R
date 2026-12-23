################################################################################
# 0) PACKAGES & GLOBAL SETTINGS
################################################################################
rm(list = ls())
library(survival)
library(dplyr)
library(ggplot2)
library(parallel)
source("helper_ltrc.R")
source("functions_timeROC_B1B2.R")
source("functions_timeROC_B1B2_11022026.R")
# Simulation parameters



# n <- 5000    # sample size per replicate
# nrep <- 3
# B_boot <- 4
nrep <- 50    # number of replicates
B_boot <- 1000    # bootstrap draws per replicate for CI

# number of cores for mclapply
n.cores <- ifelse(Sys.info()["sysname"] == "Windows", 1,
                  max(1, detectCores() - 1))

param_grid <- expand.grid(n = c(300, 2500),
                          t_scenario = 1:2,
                          l_scenario = 1:3,
                          Lmax = c(2, 5),
                          #base_seed = seq(0, 19 * nrep, by = nrep))
                          base_seed = seq(0, 39 * nrep, by = nrep))


job_id <- as.numeric(Sys.getenv('LSB_JOBINDEX'))
# job_id <- 2
n <- param_grid$n[job_id]
t_scenario <- param_grid$t_scenario[job_id]
l_scenario <- param_grid$l_scenario[job_id]
Lmax <- param_grid$Lmax[job_id]
base_seed <- param_grid$base_seed[job_id]

################################################################################
# 1) DATA GENERATION & TRUE AUC
################################################################################
GenerateData <- function(n, t_scenario, l_scenario, Lmax, rank.sim = FALSE) {
  
  
  make_data <- function(N) {
    St <- runif(N)
    Sl <- runif(N)
    
    Z <- cbind(runif(N, -1, 1), runif(N, -1, 1))
    
    
    
    if (t_scenario == 1) {
      Ttrue <- rweibull(N, 2, scale = 2 * exp(-(1 * Z[, 1] + 0.5 * Z[, 2]) / 2))
      marker <- Z[, 1]
    } else if (t_scenario == 2) {
      Ttrue <- rweibull(N, 2, scale = 2 * exp(-(2 * (Z[, 1] - 0.33) * as.integer(Z[, 1] > 0.33) + 
                                                  1 * (Z[, 1] + 0.33) * as.integer(Z[, 1] < -0.33) + 0.2 * Z[, 2]) / 2))
      marker <- Z[, 1]
    } 
    
    Lmin <- 0
    if (l_scenario == 1) {
      ## generate scenario 1: independent truncation time
      rL <- runif(N, Lmin, Lmax)
    } else if (l_scenario == 2) {
      ## generate scenario 2: correctly specified truncation model
      rL <- Lmax - (Lmax - Lmin) * Sl ^ exp(-(0.4 * Z[, 1] + 0.1 * Z[, 2]))
    } else if (l_scenario == 3) {
      ## generate scenario 3: misspecified truncation model
      rL <- Lmin + (Lmax - Lmin) * (1 - Sl ^ exp(-(0.4 * as.integer(abs(Z[, 1]) > 0.33) - 
                                                     0.4 * as.integer(abs(Z[, 1]) < 0.33) + 0.2 * Z[, 2])))
    }
    
    L <- Lmax - rL
    
    Ctrue <- runif(N, 0.5, 10)
    
    ## pweibull(5, 2, 10)
    list(data = data.frame(times = pmin(Ctrue, Ttrue), event = as.integer(Ttrue <= Ctrue),
                           entry = L, Z1 = Z[, 1], Z2 = Z[, 2], marker = marker)[Ttrue > L & Ctrue > L,],
         pop_size = N)
  }
  
  temp <- make_data(n * 3)
  data1 <- temp$data
  tot_size <- temp$pop_size
  
  while (nrow(data1) < n) {
    temp <- make_data(n * 3)
    data1 <- rbind(data1, temp$data)
    tot_size <- tot_size + temp$pop_size
  }
  
  return(list(data = data1[1:n,], 
              sample_prop = nrow(data1) / tot_size))
}


################################################################################
# 2) AUXILIARY ESTIMATORS & BOOTSTRAP‐CI
################################################################################


#surv_D_Z(time, event, entry, Z)(time - entry) - surv_Dn_Z(time, event, entry, Z)(time - entry)
## xi function from LTRC-free to truncated and censoring free data

################################################################################
# 2) AUXILIARY ESTIMATORS & BOOTSTRAP‐CI
################################################################################
# dat <- GenerateData(1000, 2, 3)
# marker <- dat$marker
# times <- dat$times
# event <- dat$event
# entry <- dat$entry
# Z <- cbind(dat$Z1, dat$Z2)

################################################################################
# 3) PARALLELIZED SIMULATION DRIVER
################################################################################
################################################################################
# 3) PARALLELIZED SIMULATION DRIVER
################################################################################
run_simulation_mc <- function(
    base_seed, n, nrep, out_times = 1.5
) {
  
  # parallel over replicates
  out <- mclapply(1:nrep, function(r) {
    #print(paste0("Rep: ", r))
    set.seed(base_seed + r)
    # generate and censor/truncate
    temp <- GenerateData(n, t_scenario, l_scenario, Lmax)
    dat <- temp$data
    sample_prop <- temp$sample_prop
    marker <- dat$marker
    times <- dat$times
    event <- dat$event # table(event)
    entry <- dat$entry
    
    Z1 <- Z2 <- cbind(dat$Z1, dat$Z2)
    
    res_mat <- matrix(NA, 29, length(out_times),
                      dimnames = list(c("nrisk", ## Number at risk
                                        "n_enter",
                                        "n_cevents", ## Cumulative events 
                                        "n_allevents",
                                        "prop_sample", 
                                        "ipw_rc_uncond", "ipw_rc_uncond_ci_lb", "ipw_rc_uncond_ci_ub",  
                                        "ipw_rc_cond", "ipw_rc_cond_ci_lb", "ipw_rc_cond_ci_ub",
                                        "ipw_ltrc_b1_v1", "ipw_ltrc_b1_v1_ci_lb", "ipw_ltrc_b1_v1_ci_ub",  
                                        "ipw_ltrc_b2_v1", "ipw_ltrc_b2_v1_ci_lb", "ipw_ltrc_b2_v1_ci_ub",
                                        # "CIPW12", "CIPW12_ci_lb", "CIPW12_ci_ub",
                                        "ipw_ltrc_b1_v2", "ipw_ltrc_b1_v2_ci_lb", "ipw_ltrc_b1_v2_ci_ub",  
                                        "ipw_ltrc_b2_v2", "ipw_ltrc_b2_v2_ci_lb", "ipw_ltrc_b2_v2_ci_ub",
                                        # "CIPW22", "CIPW22_ci_lb", "CIPW22_ci_ub",
                                        "linp_ltrc_b1", "linp_ltrc_b1_ci_lb", "linp_ltrc_b1_ci_ub",  
                                        "reg_ltrc_b2", "reg_ltrc_b2_ci_lb", "reg_ltrc_b2_ci_ub"), names(out_times)))
    
    for(k in seq_along(out_times)) {
      t0 <- out_times[k]
      res_mat["nrisk", k] <- sum(dat$entry < t0 & dat$times >= t0) 
      res_mat["n_enter", k] <- sum(dat$entry < t0) 
      res_mat["n_cevents", k] <- sum(dat$times <= t0 & dat$event == 1)
      res_mat["n_allevents", k] <- sum(dat$event == 1)
      res_mat["prop_sample", k] <- temp$sample_prop
    }
    
    ipw_rc_uncond_result <- try(auc_ipw_rc_uncond(out_times, times, marker, event, entry), silent = T)
    ipw_rc_cond_result <- try(auc_ipw_rc_cond(out_times, times, marker, event, entry, Z2), silent = T)
    
    if (class(ipw_rc_uncond_result[1]) != "try-error") res_mat["ipw_rc_uncond",] <- ipw_rc_uncond_result
    if (class(ipw_rc_cond_result[1]) != "try-error") res_mat["ipw_rc_cond",] <-  ipw_rc_cond_result
    
    ipw_ltrc_b1_v1_result <- try(auc_ipw_ltrc_b1_v1(out_times, times, marker, event, entry, t.min = 0, cc = 1, gamm = 0.25), silent = T)
    ipw_ltrc_b2_v1_result <- try(auc_ipw_ltrc_b2_v1(out_times, times, marker, event, entry, Z1, Z2, t.min = 0, cc = 1, gamm = 0.25), silent = T)
    
    if (class(ipw_ltrc_b1_v1_result[1]) != "try-error") res_mat["ipw_ltrc_b1_v1",] <- ipw_ltrc_b1_v1_result
    if (class(ipw_ltrc_b2_v1_result[1]) != "try-error") res_mat["ipw_ltrc_b2_v1",] <- ipw_ltrc_b2_v1_result
    
    ipw_ltrc_b1_v2_result <- try(auc_ipw_ltrc_b1_v2(out_times, times, marker, event, entry, t.min = 0, cc = 1, gamm = 0.25), silent = T)
    ipw_ltrc_b2_v2_result <- try(auc_ipw_ltrc_b2_v2(out_times, times, marker, event, entry, Z1, Z2, t.min = 0, cc = 1, gamm = 0.25), silent = T)
    
    if (class(ipw_ltrc_b1_v2_result[1]) != "try-error") res_mat["ipw_ltrc_b1_v2",] <- ipw_ltrc_b1_v2_result
    if (class(ipw_ltrc_b2_v2_result[1]) != "try-error") res_mat["ipw_ltrc_b2_v2",] <- ipw_ltrc_b2_v2_result
    
    linp_ltrc_b1_result <- try(auc_linp_ltrc_b1(out_times, times, marker, event, entry, cc = 1, gamm = 0.25), silent = T)
    reg_ltrc_b2_result <- try(auc_reg_ltrc_b2(out_times, times, marker, event, entry, Z2, cc = 1, gamm = 0.25), silent = T)
    
    if (class(linp_ltrc_b1_result)[1] != "try-error") res_mat["linp_ltrc_b1",] <- linp_ltrc_b1_result
    if (class(reg_ltrc_b2_result)[1] != "try-error")  res_mat["reg_ltrc_b2",] <- reg_ltrc_b2_result
    
    #dr1_result <- try(auc_dr_cox1(out_times, marker, times, event, entry, Z1, Z2), silent = T)
    #dr2_result <- try(auc_dr_cox2(out_times, marker, times, event, entry, Z1, Z2), silent = T)
    
    #if (class(dr1_result) != "try-error") res_mat["DR1",] <- dr1_result
    #if (class(dr2_result) != "try-error") res_mat["DR2",] <- dr2_result
    
    ci_results <- bootstrap_ci(out_times, times, marker, event, entry, Z1, Z2, B = B_boot, 
                               t.min = 0, cc = 1, gamm = 0.25, percentile = T)
    res_mat["ipw_rc_uncond_ci_lb",] <- ci_results$ipw_rc_uncond_ci_lb
    res_mat["ipw_rc_uncond_ci_ub",] <- ci_results$ipw_rc_uncond_ci_ub
    res_mat["ipw_rc_cond_ci_lb",] <- ci_results$ipw_rc_cond_ci_lb
    res_mat["ipw_rc_cond_ci_ub",] <- ci_results$ipw_rc_cond_ci_ub
    
    res_mat["ipw_ltrc_b1_v1_ci_lb",] <- ci_results$ipw_ltrc_b1_v1_ci_lb
    res_mat["ipw_ltrc_b1_v1_ci_ub",] <- ci_results$ipw_ltrc_b1_v1_ci_ub
    res_mat["ipw_ltrc_b2_v1_ci_lb",] <- ci_results$ipw_ltrc_b2_v1_ci_lb
    res_mat["ipw_ltrc_b2_v1_ci_ub",] <- ci_results$ipw_ltrc_b2_v1_ci_ub
    # res_mat["CIPW12_ci_lb",] <- ci_results$CIPW12_CI_LB
    # res_mat["CIPW12_ci_ub",] <- ci_results$CIPW12_CI_UB
    # 
    res_mat["ipw_ltrc_b1_v2_ci_lb",] <- ci_results$ipw_ltrc_b1_v2_ci_lb
    res_mat["ipw_ltrc_b1_v2_ci_ub",] <- ci_results$ipw_ltrc_b1_v2_ci_ub
    res_mat["ipw_ltrc_b2_v2_ci_lb",] <- ci_results$ipw_ltrc_b2_v2_ci_lb
    res_mat["ipw_ltrc_b2_v2_ci_ub",] <- ci_results$ipw_ltrc_b2_v2_ci_ub
    # res_mat["CIPW22_ci_lb",] <- ci_results$CIPW22_CI_LB
    # res_mat["CIPW22_ci_ub",] <- ci_results$CIPW22_CI_UB
    # 
    res_mat["linp_ltrc_b1_ci_lb",] <- ci_results$linp_ltrc_b1_ci_lb
    res_mat["linp_ltrc_b1_ci_ub",] <- ci_results$linp_ltrc_b1_ci_ub
    res_mat["reg_ltrc_b2_ci_lb",] <- ci_results$reg_ltrc_b2_ci_lb
    res_mat["reg_ltrc_b2_ci_ub",] <- ci_results$reg_ltrc_b2_ci_ub
    
    # res_mat["DR1_ci_lb",] <- ci_results$DR1_CI_LB
    # res_mat["DR1_ci_ub",] <- ci_results$DR1_CI_UB
    
    #res_mat["DR2_ci_lb",] <- ci_results$DR2_CI_LB
    #res_mat["DR2_ci_ub",] <- ci_results$DR2_CI_UB
    
    return(res_mat)
  }, mc.cores = n.cores)
} 

results <- run_simulation_mc(
  base_seed = base_seed,
  n = n,
  nrep = nrep,
  out_times = c(1.0, 1.6, 2.3)
)

saveRDS(results, file = sprintf("results_B1B2/LTRC_common_results_n_%s_t_scenario_%s_l_scenario_%s_Lmax_%s_seed_%s.rds", 
                                n, t_scenario, l_scenario, Lmax, base_seed))
