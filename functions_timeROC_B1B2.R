make_marker_seq <- function(marker, n_marker = 1000) {
  marker_seq0 <- sort(unique(marker))
  marker_seq1 <- c(marker_seq0[1] - 0.1, marker_seq0 + c(0.5 * diff(marker_seq0), 0.1))
  marker_seq <- sort(c(marker_seq0, marker_seq1)) ## a sequence of marker cutoffs that covers all possible sensitivity/specificity
  
  if (is.null(n_marker)) {
    marker_seq <- marker_seq
  } else if (is.integer(n_marker)) {
    if (length(marker_seq) > n_marker)
      marker_seq <- seq(min(marker), max(marker), length.out = n_marker)  ## evenly spread-out sequence for marker cutoffs
  }
  
  return(marker_seq)
}


S_C_unconditional <- function(times, event, entry, tstar = NULL) {
  nn <- length(times)
  
  fit_S_C <- survfit(Surv(times, 1 - event) ~ 1)
  fit_S_C_sum <- summary(fit_S_C)
  S_C_func <- stepfun(x = fit_S_C_sum$time, y = c(1, fit_S_C_sum$surv), right = T)
  S_C_Ti_Li <- S_C_func(times)
  
  return(S_C_Ti_Li)
}

S_C_conditional <- function(times, event, entry, Z2, tstar = NULL) {
  nn <- length(times)
  
  fit_S_C <- coxph(Surv(times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard), right = T)
  S_C_lp <- c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_Ti_Li <- chz_S_C_func(times)
  S_C_Ti_Li <- exp(-chz_S_C_Ti_Li * exp(S_C_lp))
  
  return(S_C_Ti_Li)
}

S_C_conditional_tstar <- function(times, event, entry, Z2, tstar) {
  nn <- length(times)
  
  fit_S_C <- coxph(Surv(times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard), right = T)
  S_C_lp <-  c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_Ti_Li <- chz_S_C_func(tstar)
  S_C_Ti_Li <- exp(-chz_S_C_Ti_Li * exp(S_C_lp))
  
  return(S_C_Ti_Li)
}

auc_ipw_rc_uncond <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 0.01) {
  auc_seq <- out_times * NA
  nn <- length(times)
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  Khat <- S_C_unconditional(t1, e1, l1)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    ll <- as.integer(t1 <= tstar & e1 == 1) / Khat
    rr <- as.integer(t1 > tstar) 
    
    case_idx <- which(ll > 0)
    ctrl_idx <- which(rr > 0)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    n_less <- findInterval(case_marker, ctrl_marker, left.open = TRUE) ## how many control markers are less than case markers
    n_less_equal <- findInterval(case_marker, ctrl_marker) ## how many control markers are less than or equal to case markers
    n_equal <- n_less_equal - n_less
    case_score <- n_less + 0.5 * n_equal
    num <- sum(ll[case_idx] * case_score)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  return(auc_seq)
}


auc_ipw_rc_cond <- function(out_times, times, marker, event, entry, Z2, trim = T, trim_lb = 0.01) {
  auc_seq <- out_times * NA
  
  nn <- length(times)
  
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  Z21 <- Z2[m_o, , drop = F]
  
  Khat <- S_C_conditional(t1, e1, l1, Z21)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    Khat2 <- S_C_conditional_tstar(t1, e1, l1, Z21, tstar)
    
    if (trim == T) {
      Khat2 <- pmax(Khat2, trim_lb, na.rm = T)
    }
    
    
    case_idx <- which(t1 <= tstar & e1 == 1)
    ctrl_idx <- which(t1 > tstar)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- 1 / Khat[case_idx]
    rr <- 1 / Khat2[ctrl_idx]
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    rr_cumsum <- c(0, cumsum(rr))
    n_le <- findInterval(case_marker, ctrl_marker, left.open = TRUE) ## how many control markers are less than case markers
    n_leq <- findInterval(case_marker, ctrl_marker) ## how many control markers are less than or equal to case markers
    
    score_le <- ll * rr_cumsum[n_le + 1]
    score_leq <- ll * rr_cumsum[n_leq + 1]
    score_eq <- score_leq - score_le
    
    num <- sum(score_le + 0.5 * score_eq)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  
  return(auc_seq)
}

H_CT <- function(a, times, entry, event, cc = 1, gamm = 0.25) {

  ## order by entry time
  entry_sorted <- sort(entry)
  
  
  skm <- km_ltrc_ly(time = times, event = event, entry = entry,
                    cc = cc, gamm = gamm)
  surv <- stepfun(skm$time, c(1, skm$surv))(entry_sorted)
  surv <- pmax(surv, 1e-3)
  
  # km_C <- survfit(Surv(entry, times, event = 1 - event) ~ 1, timefix = FALSE)
  # skm_C <- summary(km_C, times = sort(entry))
  # surv_C <- stepfun(skm_C$time, c(1, skm_C$surv))(entry)
  
  skm_C <- km_ltrc_ly(time = times, event = 1 - event, entry = entry,
                      cc = cc, gamm = gamm)
  surv_C <- stepfun(skm_C$time, c(1, skm_C$surv))(entry_sorted)
  surv_C <- pmax(surv_C, 1e-3)
  
  w  <- 1 / (surv * surv_C)
  w_cumsum <- cumsum(w)
  ss <- entry_sorted
  
  w_cumsum[findInterval(a, ss, left.open = FALSE, rightmost.closed = TRUE)] / sum(w)
}

K_CT <- function(entry, times, event, cc = 1, gamm = 0.25) {
  # Q <- survfit(Surv(time = entry, time2 = times, 1 - event) ~ 1)
  # qs <- summary(Q)
  
  qs <- km_ltrc_ly(time = times, event = 1 - event, entry = entry,
                   cc = cc, gamm = gamm)
  
  Qhat <- stepfun(qs$time, c(1, qs$surv), right = T)(times)
  Hhat <- H_CT(times - 1e-5, times, entry, event, cc = cc, gamm = gamm)
  
  ## only need the weights for uncensored observations
  
  return((Qhat * Hhat)[event == 1])
}




## obtain the conditional distribution function P(L <= t+ | Z)



K_conditional_CT <- function(times, event, entry, Z1, Z2, cc = 1, gamm = 0.25) {
  nn <- length(times)
  
  # fit_S_C <- coxph(Surv(time = entry, time2 = times, 1 - event) ~ Z2, x = T)
  # chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  # chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard))
  fit_S_C <- coxph(Surv(time = entry, time2 = times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz_ltrc_ly(fit_S_C, cc = cc, gamm = gamm)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$cumhaz), right = T)
  
  S_C_lp <- c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_Ti_Zi <- chz_S_C_func(times)
  S_C_Ti_Zi <- exp(-chz_S_C_Ti_Zi * exp(S_C_lp))
  
  
  tau <- max(times) + 0.1
  rentry <- (tau - entry)
  rtimes <- (tau - times)
  fit_L <- coxph(Surv(time = rtimes, time2 = rentry, event = rep(1, length(times))) ~ Z1)
  
  L_lp <- c(Z1 %*% coef(fit_L))
  
  ## cumulative hazard function
  # chz_L_Z <- basehaz(fit_L, centered = F)
  # chz_T_Z <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = T)(rtimes)
  
  chz_L_Z <- basehaz_ltrc_ly(fit_L, cc = cc, gamm = gamm)
  chz_T_Z <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = T)(rtimes)
  
  
  G_Ti_Zi <- exp(-chz_T_Z * exp(L_lp))
  
  K_Ti_Zi <- (S_C_Ti_Zi * G_Ti_Zi)[event == 1]
  
  return(K_Ti_Zi)
}

K_conditional_tstar_CT <- function(times, event, entry, Z1, Z2, tstar = NULL,
                                   cc = 1, gamm = 0.25) {
  nn <- length(times)
  tau <- max(times) + 0.1
  rentry <- tau - entry
  rtimes <- tau - times
  
  # fit_S_C <- coxph(Surv(time = entry, time2 = times, 1 - event) ~ Z2, x = T)
  # chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  # chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard))
  
  fit_S_C <- coxph(Surv(time = entry, time2 = times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz_ltrc_ly(fit_S_C, cc = cc, gamm = gamm)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$cumhaz), right = T)
  
  S_C_lp <-  c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_tstar_Zi <- chz_S_C_func(tstar)
  S_C_tstar_Zi <- exp(-chz_S_C_tstar_Zi * exp(S_C_lp))
  
  tau <- max(times) + quantile(times, 0.01)
  rtimes <- tau - times ## reverse time
  rentry <- tau - entry ## reverse entry time
  
  fit_L <- coxph(Surv(time = rtimes, time2 = rentry, event = rep(1, length(times))) ~ Z1)
  
  L_lp <- c(Z1 %*% coef(fit_L))
  
  ## cumulative hazard function
  # chz_L_Z <- basehaz(fit_L, centered = F)
  # chz_tstar_Z <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = T)(tau - tstar)
  
  chz_L_Z <- basehaz_ltrc_ly(fit_L, cc = cc, gamm = gamm)
  chz_tstar_Z <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = T)(tau - tstar)
  
  G_tstar_Zi <- exp(-chz_tstar_Z * exp(L_lp))
  
  K_tstar_Zi <- S_C_tstar_Zi * G_tstar_Zi
  
  return(K_tstar_Zi)
}



auc_ipw_ltrc_b1_v1 <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25) {
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    n_entry_lt <- rank(entry, ties.method = "min") - 1 ## How many other L's are less than this L
    times_sorted <- sort(times)
    n_time_lt <- findInterval(entry, times_sorted, left.open = TRUE) ## how many T's are less than L? 
    l_at_risk <- n_entry_lt - n_time_lt
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  auc_seq <- out_times * NA
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  
  
  Khat <- K_CT(l1, t1, e1, cc, gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    case_idx <- which(t1 <= tstar & e1 == 1 & t1 > t.min)
    ctrl_idx <- which(t1 > tstar & e1 == 1)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- 1 / Khat[t1[e1 == 1] <= tstar & t1[e1 == 1] > t.min]
    rr <- 1 / Khat[t1[e1 == 1] > tstar]
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    rr_cumsum <- c(0, cumsum(rr))
    n_le <- findInterval(case_marker, ctrl_marker, left.open = TRUE) ## how many control markers are less than case markers
    n_leq <- findInterval(case_marker, ctrl_marker) ## how many control markers are less than or equal to case markers
    
    score_le <- ll * rr_cumsum[n_le + 1]
    score_leq <- ll * rr_cumsum[n_leq + 1]
    score_eq <- score_leq - score_le
    
    num <- sum(score_le + 0.5 * score_eq)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  return(auc_seq)
}


auc_ipw_ltrc_b2_v1 <- function(out_times, times, marker, event, entry, 
                               Z1, Z2, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25) {
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    n_entry_lt <- rank(entry, ties.method = "min") - 1 ## How many other L's are less than this L
    times_sorted <- sort(times)
    n_time_lt <- findInterval(entry, times_sorted, left.open = TRUE) ## how many T's are less than L? 
    l_at_risk <- n_entry_lt - n_time_lt
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  auc_seq <- out_times * NA
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  Z11 <- Z1[m_o, , drop = F]  
  Z21 <- Z2[m_o, , drop = F]
  
  Khat <- K_conditional_CT(t1, e1, l1, Z11, Z21, cc = cc, gamm = gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    case_idx <- which(t1 <= tstar & e1 == 1 & times > t.min)
    ctrl_idx <- which(t1 > tstar & e1 == 1)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- 1 / Khat[t1[e1 == 1] <= tstar & t1[e1 == 1] > t.min]
    rr <- 1 / Khat[t1[e1 == 1] > tstar]
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    rr_cumsum <- c(0, cumsum(rr))
    n_le <- findInterval(case_marker, ctrl_marker, left.open = TRUE) ## how many control markers are less than case markers
    n_leq <- findInterval(case_marker, ctrl_marker) ## how many control markers are less than or equal to case markers
    
    score_le <- ll * rr_cumsum[n_le + 1]
    score_leq <- ll * rr_cumsum[n_leq + 1]
    score_eq <- score_leq - score_le
    
    num <- sum(score_le + 0.5 * score_eq)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  
  return(auc_seq)
}



auc_ipw_ltrc_b1_v2 <- function(out_times, times, marker, event, entry, 
                               trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25) {
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    n_entry_lt <- rank(entry, ties.method = "min") - 1 ## How many other L's are less than this L
    times_sorted <- sort(times)
    n_time_lt <- findInterval(entry, times_sorted, left.open = TRUE) ## how many T's are less than L? 
    l_at_risk <- n_entry_lt - n_time_lt
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  auc_seq <- out_times * NA
  
  nn <- length(times)
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  
  Khat <- K_CT(l1, t1, e1, cc = cc, gamm = gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    case_idx <- which(t1 <= tstar & e1 == 1 & t1 > t.min)
    ctrl_idx <- which(t1 > tstar & l1 < tstar)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- 1 / Khat[t1[e1 == 1] <= tstar & t1[e1 == 1] > t.min]
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ctrl_marker <- m1[ctrl_idx]
    case_marker <- m1[case_idx]
    
    n_less <- findInterval(case_marker, ctrl_marker, left.open = TRUE) 
    ## how many control markers are less than the case marker
    n_less_equal <- findInterval(case_marker, ctrl_marker)
    ## how many control markers are less than or equal to the case marker
    n_equal <- n_less_equal - n_less
    
    case_score <- n_less + 0.5 * n_equal
    num <- sum(ll * case_score)
    den <- sum(ll) * length(ctrl_idx)
    
    auc_seq[jj] <- num / den
  }
  return(auc_seq)
}



auc_ipw_ltrc_b2_v2 <- function(out_times, times, marker, event, entry, Z1, Z2, 
                               trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25) {
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    n_entry_lt <- rank(entry, ties.method = "min") - 1 ## How many other L's are less than this L
    times_sorted <- sort(times)
    n_time_lt <- findInterval(entry, times_sorted, left.open = TRUE) ## how many T's are less than L? 
    l_at_risk <- n_entry_lt - n_time_lt
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  auc_seq <- out_times * NA
  
  nn <- length(times)
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  Z11 <- Z1[m_o, , drop = F]
  Z21 <- Z2[m_o, , drop = F]
  
  Khat <- K_conditional_CT(t1, e1, l1, Z11, Z21, cc = cc, gamm = gamm)
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    K_tstar_Zi <- K_conditional_tstar_CT(t1, e1, l1, Z11, Z21, tstar, cc = cc, gamm = gamm)
    
    if (trim == T) {
      K_tstar_Zi <- pmax(K_tstar_Zi, trim_lb, na.rm = T)
    }
    
    case_idx <- which(t1 <= tstar & e1 == 1 & t1 > t.min)
    ctrl_idx <- which(t1 > tstar & l1 < tstar)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- 1 / Khat[t1[e1 == 1] <= tstar & t1[e1 == 1] > t.min]
    rr <- 1 / K_tstar_Zi[ctrl_idx]
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    rr_cumsum <- c(0, cumsum(rr))
    n_le <- findInterval(case_marker, ctrl_marker, left.open = TRUE) ## how many control markers are less than case markers
    n_leq <- findInterval(case_marker, ctrl_marker) ## how many control markers are less than or equal to case markers
    
    score_le <- ll * rr_cumsum[n_le + 1]
    score_leq <- ll * rr_cumsum[n_leq + 1]
    score_eq <- score_leq - score_le
    
    num <- sum(score_le + 0.5 * score_eq)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  
  return(auc_seq)
}



auc_linp_ltrc_b1 <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 1e-3,
                           cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T, cc_t = 1, gamm_t = 0.25) {
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    n_entry_lt <- rank(entry, ties.method = "min") - 1 ## How many other L's are less than this L
    times_sorted <- sort(times)
    n_time_lt <- findInterval(entry, times_sorted, left.open = TRUE) ## how many T's are less than L? 
    l_at_risk <- n_entry_lt - n_time_lt
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  auc_seq <- out_times * NA
  
  nn <- length(times)

  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  
  
  # km <- survfit(Surv(time = entry, time2 = times, event = event) ~ 1, timefix = T)
  # kms <- summary(km)
  kms <- km_ltrc_ly(time = t1, event = e1, entry = l1, cc = cc, gamm = gamm)
  ntimes <- length(kms$time)
  # survival function at time
  survfunc_t <- stepfun(x = kms$time, y = c(1, kms$surv), right = F)
  # survival function at time-
  survfunc_tn <- stepfun(x = kms$time, y = c(1, kms$surv), right = T)
  ## surv_T: survival function at time, surv_T_xn: survival function at time-
  
  surv_tn <- survfunc_tn(t1)
  
  
  R_t <- 1:nn * NA
  for (i in 1:nn) {
    R_t[i] <- mean(t1 >= t1[i] & l1 < t1[i])
  }
  
  if (trim == T){
    R_t <- pmax(R_t, trim_lb)
  }
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    surv_tstar <- survfunc_t(tstar)
    
    case_idx <- which(t1 <= tstar & e1 == 1 & t1 > t.min)
    ctrl_idx <- which(t1 > tstar & l1 < tstar)
    
    if(length(case_idx) == 0 || length(ctrl_idx) == 0){
      next
    }
    
    ll <- surv_tn[case_idx] / pmax(R_t[case_idx], trim_lb)
    
    case_marker <- m1[case_idx]
    ctrl_marker <- m1[ctrl_idx]
    
    
    n_less_equal <- findInterval(case_marker, ctrl_marker)
    ## how many control markers are less than or equal to the case marker
    n_greater <- length(ctrl_marker) - n_less_equal
    ## how many control markers are greater than the case marker
    
    num <- sum(ll * n_greater)
    den <- nn * (1 - surv_tstar) * length(ctrl_idx)
    
    auc_seq[jj] <- 1 - num / den
  }
  return(auc_seq)
}


auc_reg_ltrc_b2 <- function(out_times, times, marker, event, entry, 
                            Z2, trim = T, tol = 1e-3,
                            cc = 1, gamm = 0.25) {
  auc_seq <- out_times * NA
  
  nn <- length(times)
  
  ## rank time, marker, event, and entry time by marker values
  m_o <- order(marker)
  m1 <- marker[m_o]
  t1 <- times[m_o]
  e1 <- event[m_o]
  l1 <- entry[m_o]
  Z21 <- Z2[m_o, , drop = F]
  
  modelT <- coxph(Surv(time = l1, time2 = t1, event = e1) ~ Z21)
  # chzT <- basehaz(modelT, centered = FALSE) ## cumulative hazard
  # chzT_func <- stepfun(x = chzT$time, y = c(0, chzT$hazard))
  
  chzT <- basehaz_ltrc_ly(obj = modelT, cc = cc, gamm = gamm)
  chzT_func <- stepfun(x = chzT$time, y = c(0, chzT$cumhaz))
  
  ## cumulative hazard function of T evaluated at L
  chz_T_L <- chzT_func(l1)
  
  lp_T <- c(Z21 %*% coef(modelT)) ## linear predictor for Cox model
  
  ## survival function of T evaluated at L
  surv_T_L <- exp(-chz_T_L * exp(lp_T))
  
  modelC <- coxph(Surv(time = l1, time2 = t1, event = 1 - e1) ~ Z21)
  # chzC <- basehaz(modelC, centered = FALSE) ## cumulative hazard
  # chzC_func <- stepfun(x = chzC$time, y = c(0, chzC$hazard))
  chzC <- basehaz_ltrc_ly(obj = modelC, cc = cc, gamm = gamm)
  chzC_func <- stepfun(x = chzC$time, y = c(0, chzC$cumhaz))
  
  ## cumulative hazard function of C evaluated at L
  chz_C_L <- chzC_func(l1)
  
  lp_C <- c(Z21 %*% coef(modelC)) ## linear predictor for Cox model
  
  ## survival function of T evaluated at L
  surv_C_L <- exp(-chz_C_L * exp(lp_C))
  
  
  
  ## trim the estimated survival function for stability
  
  denom <- surv_T_L * surv_C_L
  
  if (trim == T) {
    denom <- pmax(denom, tol, na.rm = T)
  }
  
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    ## cumulative hazard function of T evaluated at tstar
    chz_T_tstar <- chzT_func(tstar)
    
    ## survival function of T evaluated at L
    surv_T_tstar <- exp(-chz_T_tstar * exp(lp_T))
    
    
    ll <- (1 - surv_T_tstar) / denom
    rr <- surv_T_tstar / denom
    
    rr_cumsum <- c(0, cumsum(rr))
    n_le <- findInterval(m1, m1, left.open = TRUE) ## how many control markers are less than case markers
    n_leq <- findInterval(m1, m1) ## how many control markers are less than or equal to case markers
    
    score_le <- ll * rr_cumsum[n_le + 1]
    score_leq <- ll * rr_cumsum[n_leq + 1]
    score_eq <- score_leq - score_le
    
    num <- sum(score_le + 0.5 * score_eq)
    
    den <- sum(ll) * sum(rr)
    
    auc_seq[jj] <- num / den
  }
  return(auc_seq)
}



bootstrap_ci <- function(out_times, times, marker, event, entry, Z1, Z2, B = B_boot, 
                         conf.level = 0.95, percentile = T,
                         cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                         cc_t = 1, gamm_t = 0.25) {
  nn <- length(times)
  aa <- 1 - conf.level
  
  auc_results <- lapply(1:B, function(b) {
    print(paste0("Boot:", b))
    set.seed(b)
    
    resamp <- sample(nn, replace = T)
    
    ipw_rc_uncond_result <- try(auc_ipw_rc_uncond(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp]), silent = T)
    ipw_rc_cond_result <- try(auc_ipw_rc_cond(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp], Z2[resamp, ,drop = FALSE]), silent = T)
    
    if (class(ipw_rc_uncond_result[1]) == "try-error") ipw_rc_uncond_result <- rep(NA, length(out_times))
    if (class(ipw_rc_cond_result[1]) == "try-error") ipw_rc_cond_result <- rep(NA, length(out_times))
    
    ipw_ltrc_b1_v1_result <- try(auc_ipw_ltrc_b1_v1(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp],
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    ipw_ltrc_b2_v1_result <- try(auc_ipw_ltrc_b2_v1(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp], Z1[resamp, ,drop = FALSE], Z2[resamp, ,drop = FALSE],
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    
    if (class(ipw_ltrc_b1_v1_result[1]) == "try-error") ipw_ltrc_b1_v1_result <- rep(NA, length(out_times))
    if (class(ipw_ltrc_b2_v1_result[1]) == "try-error") ipw_ltrc_b2_v1_result <- rep(NA, length(out_times))
    
    ipw_ltrc_b1_v2_result <- try(auc_ipw_ltrc_b1_v2(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp],
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    ipw_ltrc_b2_v2_result <- try(auc_ipw_ltrc_b2_v2(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp], Z1[resamp, ,drop = FALSE], Z2[resamp, ,drop = FALSE],
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    
    if (class(ipw_ltrc_b1_v2_result[1]) == "try-error") ipw_ltrc_b1_v2_result <- rep(NA, length(out_times))
    if (class(ipw_ltrc_b2_v2_result[1]) == "try-error") ipw_ltrc_b2_v2_result <- rep(NA, length(out_times))
    
    ltrc_linp_result <- try(auc_linp_ltrc_b1(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp], cc = cc, gamm = gamm), silent = T)
    ltrc_reg_result <- try(auc_reg_ltrc_b2(out_times, times[resamp], marker[resamp], event[resamp], entry[resamp], Z2[resamp, ,drop = FALSE], cc = cc, gamm = gamm), silent = T)
    
    if (class(ltrc_linp_result)[1] == "try-error") ltrc_linp_result <- rep(NA, length(out_times))
    if (class(ltrc_reg_result)[1] == "try-error")  ltrc_reg_result <- rep(NA, length(out_times))
    
    list(ipw_rc_uncond_result = ipw_rc_uncond_result, 
         ipw_rc_cond_result = ipw_rc_cond_result,
         ipw_ltrc_b1_v1_result = ipw_ltrc_b1_v1_result,
         ipw_ltrc_b2_v1_result = ipw_ltrc_b2_v1_result,
         ipw_ltrc_b1_v2_result = ipw_ltrc_b1_v2_result,
         ipw_ltrc_b2_v2_result = ipw_ltrc_b2_v2_result,
         ltrc_linp_result = ltrc_linp_result, 
         ltrc_reg_result = ltrc_reg_result)
  })
  
  expit <- function(x) exp(-exp(x))
  logit <- function(x) log(-log(x))
  # expit <- function(x) exp(-exp(x) + 1e-4) - 1e-4
  # logit <- function(x) log(-log(x + 1e-4) + 1e-4)
  
  #dr1_auc <- matrix(sapply(auc_results, function(x) x$dr1_result), nrow = length(out_times))
  ipw_rc_uncond_auc <- matrix(sapply(auc_results, function(x) x$ipw_rc_uncond_result), nrow = length(out_times))
  ipw_rc_cond_auc <- matrix(sapply(auc_results, function(x) x$ipw_rc_cond_result), nrow = length(out_times))
  ipw_ltrc_b1_v1_auc <- matrix(sapply(auc_results, function(x) x$ipw_ltrc_b1_v1_result), nrow = length(out_times))
  ipw_ltrc_b2_v1_auc <- matrix(sapply(auc_results, function(x) x$ipw_ltrc_b2_v1_result), nrow = length(out_times))
  # cipw12_auc <- matrix(sapply(auc_results, function(x) x$cipw12_result), nrow = length(out_times))
  ipw_ltrc_b1_v2_auc <- matrix(sapply(auc_results, function(x) x$ipw_ltrc_b1_v2_result), nrow = length(out_times))
  ipw_ltrc_b2_v2_auc <- matrix(sapply(auc_results, function(x) x$ipw_ltrc_b2_v2_result), nrow = length(out_times))
  # cipw22_auc <- matrix(sapply(auc_results, function(x) x$cipw22_result), nrow = length(out_times))
  linp_ltrc_b1_auc <- matrix(sapply(auc_results, function(x) x$ltrc_linp_result), nrow = length(out_times))
  reg_ltrc_b2_auc <- matrix(sapply(auc_results, function(x) x$ltrc_reg_result), nrow = length(out_times))
  
  if (percentile == T) {
    # dr1_ci_lb <- apply(dr1_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    # dr1_ci_ub <- apply(dr1_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    # 
    # dr2_auc <- matrix(sapply(auc_results, function(x) x$dr2_result), nrow = length(out_times))
    # dr2_ci_lb <- apply(dr2_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    # dr2_ci_ub <- apply(dr2_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    ipw_rc_uncond_ci_lb <- apply(ipw_rc_uncond_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_rc_uncond_ci_ub <- apply(ipw_rc_uncond_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    ipw_rc_cond_ci_lb <- apply(ipw_rc_cond_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_rc_cond_ci_ub <- apply(ipw_rc_cond_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    ipw_ltrc_b1_v1_ci_lb <- apply(ipw_ltrc_b1_v1_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_ltrc_b1_v1_ci_ub <- apply(ipw_ltrc_b1_v1_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    ipw_ltrc_b2_v1_ci_lb <- apply(ipw_ltrc_b2_v1_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_ltrc_b2_v1_ci_ub <- apply(ipw_ltrc_b2_v1_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    # cipw12_ci_lb <- apply(cipw12_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    # cipw12_ci_ub <- apply(cipw12_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    # 
    ipw_ltrc_b1_v2_ci_lb <- apply(ipw_ltrc_b1_v2_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_ltrc_b1_v2_ci_ub <- apply(ipw_ltrc_b1_v2_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    ipw_ltrc_b2_v2_ci_lb <- apply(ipw_ltrc_b2_v2_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    ipw_ltrc_b2_v2_ci_ub <- apply(ipw_ltrc_b2_v2_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    # cipw22_ci_lb <- apply(cipw22_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    # cipw22_ci_ub <- apply(cipw22_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    # 
    linp_ltrc_b1_ci_lb <- apply(linp_ltrc_b1_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    linp_ltrc_b1_ci_ub <- apply(linp_ltrc_b1_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
    
    reg_ltrc_b2_ci_lb <- apply(reg_ltrc_b2_auc, 1, function(x) quantile(x, aa / 2, na.rm = T))
    reg_ltrc_b2_ci_ub <- apply(reg_ltrc_b2_auc, 1, function(x) quantile(x, 1 - aa / 2, na.rm = T))
  } else {
    # each core does a subset of bootstrap resamples
    ipw_rc_uncond_result <- try(auc_ipw_rc_uncond(out_times, times, marker, event, entry), silent = T)
    ipw_rc_cond_result <- try(auc_ipw_rc_cond(out_times, times, marker, event, entry, Z2), silent = T)
    
    if (class(ipw_rc_uncond_result[1]) == "try-error") ipw_rc_uncond_result <- rep(NA, length(out_times))
    if (class(ipw_rc_cond_result[1]) == "try-error") ipw_rc_cond_result <- rep(NA, length(out_times))
    
    ipw_ltrc_b1_v1_result <- try(auc_ipw_ltrc_b1_v1(out_times, times, marker, event, entry,
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    ipw_ltrc_b2_v1_result <- try(auc_ipw_ltrc_b2_v1(out_times, times, marker, event, entry, Z1, Z2,
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    
    if (class(ipw_ltrc_b1_v1_result[1]) == "try-error") ipw_ltrc_b1_v1_result <- rep(NA, length(out_times))
    if (class(ipw_ltrc_b2_v1_result[1]) == "try-error") ipw_ltrc_b2_v1_result <- rep(NA, length(out_times))
    
    ipw_ltrc_b1_v2_result <- try(auc_ipw_ltrc_b1_v2(out_times, times, marker, event, entry,
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    ipw_ltrc_b2_v2_result <- try(auc_ipw_ltrc_b2_v2(out_times, times, marker, event, entry, Z1, Z2,
                                                    cc = cc, gamm = gamm, t.min = t.min, auto.t.min = auto.t.min,
                                                    cc_t = cc_t, gamm_t = gamm_t), silent = T)
    
    if (class(ipw_ltrc_b1_v2_result[1]) == "try-error") ipw_ltrc_b1_v2_result <- rep(NA, length(out_times))
    if (class(ipw_ltrc_b2_v2_result[1]) == "try-error") ipw_ltrc_b2_v2_result <- rep(NA, length(out_times))
    
    ltrc_linp_result <- try(auc_linp_ltrc_b1(out_times, times, marker, event, entry,
                                         cc = cc, gamm = gamm), silent = T)
    ltrc_reg_result <- try(auc_reg_ltrc_b2(out_times, times, marker, event, entry, Z2,
                                           cc = cc, gamm = gamm), silent = T)
    
    if (class(ltrc_linp_result)[1] == "try-error") ltrc_linp_result <- rep(NA, length(out_times))
    if (class(ltrc_reg_result)[1] == "try-error")  ltrc_reg_result <- rep(NA, length(out_times))
    
    
    ipw_rc_uncond_logit_se <- apply(logit(ipw_rc_uncond_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_rc_uncond_ci_lb <- expit(logit(ipw_rc_uncond_result) + qnorm(1 - aa / 2) * ipw_rc_uncond_logit_se)
    ipw_rc_uncond_ci_ub <- expit(logit(ipw_rc_uncond_result) - qnorm(1 - aa / 2) * ipw_rc_uncond_logit_se)
    
    ipw_rc_cond_logit_se <- apply(logit(ipw_rc_cond_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_rc_cond_ci_lb <- expit(logit(ipw_rc_cond_result) + qnorm(1 - aa / 2) * ipw_rc_cond_logit_se)
    ipw_rc_cond_ci_ub <- expit(logit(ipw_rc_cond_result) - qnorm(1 - aa / 2) * ipw_rc_cond_logit_se)
    
    ipw_ltrc_b1_v1_logit_se <- apply(logit(ipw_ltrc_b1_v1_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_ltrc_b1_v1_ci_lb <- expit(logit(ipw_ltrc_b1_v1_result) + qnorm(1 - aa / 2) * ipw_ltrc_b1_v1_logit_se)
    ipw_ltrc_b1_v1_ci_ub <- expit(logit(ipw_ltrc_b1_v1_result) - qnorm(1 - aa / 2) * ipw_ltrc_b1_v1_logit_se)
    
    ipw_ltrc_b2_v1_logit_se <- apply(logit(ipw_ltrc_b2_v1_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_ltrc_b2_v1_ci_lb <- expit(logit(ipw_ltrc_b2_v1_result) + qnorm(1 - aa / 2) * ipw_ltrc_b2_v1_logit_se)
    ipw_ltrc_b2_v1_ci_ub <- expit(logit(ipw_ltrc_b2_v1_result) - qnorm(1 - aa / 2) * ipw_ltrc_b2_v1_logit_se)
    
    ipw_ltrc_b1_v2_logit_se <- apply(logit(ipw_ltrc_b1_v2_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_ltrc_b1_v2_ci_lb <- expit(logit(ipw_ltrc_b1_v2_result) + qnorm(1 - aa / 2) * ipw_ltrc_b1_v2_logit_se)
    ipw_ltrc_b1_v2_ci_ub <- expit(logit(ipw_ltrc_b1_v2_result) - qnorm(1 - aa / 2) * ipw_ltrc_b1_v2_logit_se)
    
    ipw_ltrc_b2_v2_logit_se <- apply(logit(ipw_ltrc_b2_v2_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    ipw_ltrc_b2_v2_ci_lb <- expit(logit(ipw_ltrc_b2_v2_result) + qnorm(1 - aa / 2) * ipw_ltrc_b2_v2_logit_se)
    ipw_ltrc_b2_v2_ci_ub <- expit(logit(ipw_ltrc_b2_v2_result) - qnorm(1 - aa / 2) * ipw_ltrc_b2_v2_logit_se)
    
    linp_ltrc_b1_logit_se <- apply(logit(linp_ltrc_b1_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    linp_ltrc_b1_ci_lb <- expit(logit(linp_ltrc_b1_result) + qnorm(1 - aa / 2) * linp_ltrc_b1_logit_se)
    linp_ltrc_b1_ci_ub <- expit(logit(linp_ltrc_b1_result) - qnorm(1 - aa / 2) * linp_ltrc_b1_logit_se)
    
    reg_ltrc_b2_logit_se <- apply(logit(reg_ltrc_b2_auc), 1, function(x) sd(x[!is.infinite(x)], na.rm = T))
    reg_ltrc_b2_ci_lb <- expit(logit(reg_ltrc_b2_result) + qnorm(1 - aa / 2) * reg_ltrc_b2_logit_se)
    reg_ltrc_b2_ci_ub <- expit(logit(reg_ltrc_b2_result) - qnorm(1 - aa / 2) * reg_ltrc_b2_logit_se)
  }
  
  list(ipw_rc_uncond_ci_lb = ipw_rc_uncond_ci_lb, ipw_rc_uncond_ci_ub = ipw_rc_uncond_ci_ub,
       ipw_rc_cond_ci_lb = ipw_rc_cond_ci_lb, ipw_rc_cond_ci_ub = ipw_rc_cond_ci_ub,
       ipw_ltrc_b1_v1_ci_lb = ipw_ltrc_b1_v1_ci_lb, ipw_ltrc_b1_v1_ci_ub = ipw_ltrc_b1_v1_ci_ub,
       ipw_ltrc_b2_v1_ci_lb = ipw_ltrc_b2_v1_ci_lb, ipw_ltrc_b2_v1_ci_ub = ipw_ltrc_b2_v1_ci_ub,
       ipw_ltrc_b1_v2_ci_lb = ipw_ltrc_b1_v2_ci_lb, ipw_ltrc_b1_v2_ci_ub = ipw_ltrc_b1_v2_ci_ub,
       ipw_ltrc_b2_v2_ci_lb = ipw_ltrc_b2_v2_ci_lb, ipw_ltrc_b2_v2_ci_ub = ipw_ltrc_b2_v2_ci_ub,
       linp_ltrc_b1_ci_lb = linp_ltrc_b1_ci_lb, linp_ltrc_b1_ci_ub = linp_ltrc_b1_ci_ub,
       reg_ltrc_b2_ci_lb = reg_ltrc_b2_ci_lb, reg_ltrc_b2_ci_ub = reg_ltrc_b2_ci_ub)  
}