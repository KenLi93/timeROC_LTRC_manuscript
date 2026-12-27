## make a sequence of marker cutoffs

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


S_D_unconditional <- function(times, event, entry, tstar = NULL) {
  nn <- length(times)
  
  fit_S_D <- survfit(Surv(times - entry, 1 - event) ~ 1)
  fit_S_D_sum <- summary(fit_S_D)
  S_D_func <- stepfun(x = fit_S_D_sum$time, y = c(1, fit_S_D_sum$surv))
  S_D_Ti_Li <- S_D_func(times - entry)
  
  return(S_D_Ti_Li)
}

S_D_conditional <- function(times, event, entry, Z2, tstar = NULL) {
  nn <- length(times)
  
  fit_S_D <- coxph(Surv(times - entry, 1 - event) ~ Z2, x = T)
  chz_S_D <- basehaz(fit_S_D, centered = FALSE)
  chz_S_D_func <- stepfun(x = chz_S_D$time, y = c(0, chz_S_D$hazard))
  S_D_lp <- c(Z2 %*% coef(fit_S_D))
  
  chz_S_D_Ti_Li <- chz_S_D_func(times - entry)
  S_D_Ti_Li <- exp(-chz_S_D_Ti_Li * exp(S_D_lp))
  
  return(S_D_Ti_Li)
}


S_C_unconditional <- function(times, event, entry) {
  nn <- length(times)
  
  fit_S_C <- survfit(Surv(times, 1 - event) ~ 1)
  fit_S_C_sum <- summary(fit_S_C)
  S_C_func <- stepfun(x = fit_S_C_sum$time, y = c(1, fit_S_C_sum$surv))
  S_C_Ti_Li <- S_C_func(times)
  
  return(S_C_Ti_Li)
}



S_C_conditional <- function(times, event, entry, Z2) {
  nn <- length(times)
  
  fit_S_C <- coxph(Surv(times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard))
  S_C_lp <- c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_Ti_Li <- chz_S_C_func(times)
  S_C_Ti_Li <- exp(-chz_S_C_Ti_Li * exp(S_C_lp))
  
  return(S_C_Ti_Li)
}

S_C_conditional_tstar <- function(times, event, entry, Z2, tstar) {
  nn <- length(times)
  
  fit_S_C <- coxph(Surv(times, 1 - event) ~ Z2, x = T)
  chz_S_C <- basehaz(fit_S_C, centered = FALSE)
  chz_S_C_func <- stepfun(x = chz_S_C$time, y = c(0, chz_S_C$hazard))
  S_C_lp <- c(Z2 %*% coef(fit_S_C))
  
  chz_S_C_Ti_Li <- chz_S_C_func(tstar)
  S_C_Ti_Li <- exp(-chz_S_C_Ti_Li * exp(S_C_lp))
  
  return(S_C_Ti_Li)
}

roc_ipw_rc_uncond <- function(out_times, times, marker, event, entry, 
                              n_marker = 1000, trim = T, trim_lb = 0.01) {
  
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  nn <- length(times)
  Khat <- S_C_unconditional(times, event, entry)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    ll <- as.integer(times <= tstar & event == 1) / Khat
    rr <- as.integer(times > tstar) 
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum(as.integer(marker >= cc) * ll) / sum(ll)
      sp[ci] <- sum(as.integer(marker < cc) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  return(roc_list)
}


roc_ipw_rc_cond <- function(out_times, times, marker, event, entry, Z2, 
                            n_marker = 1000, trim = T, trim_lb = 0.01) {
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  nn <- length(times)
  Khat <- S_C_conditional(times, event, entry, Z2)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    Khat2 <- S_C_conditional_tstar(times, event, entry, Z2, tstar)
    
    if (trim == T) {
      Khat2 <- pmax(Khat2, trim_lb, na.rm = T)
    }
    
    ll <- as.integer(times <= tstar & event == 1) / Khat
    rr <- as.integer(times > tstar)  / Khat2
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum(as.integer(marker >= cc) * ll) / sum(ll)
      sp[ci] <- sum(as.integer(marker < cc) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  
  return(roc_list)
}

## 
H <- function(a, times, entry, event, cc = 1, gamm = 0.25) {
  # km <- survfit(Surv(entry, times, event) ~ 1, timefix = FALSE)
  # skm <- summary(km, times = sort(entry))
  # surv <- stepfun(skm$time, c(1, skm$surv))(entry)
  skm <- km_ltrc_ly(time = times, event = event, entry = entry,
                    cc = cc, gamm = gamm)
  surv <- stepfun(skm$time, c(1, skm$surv))(entry)
  surv <- pmax(surv, 1e-3)
  w  <- 1 / surv
  ss <- entry
  sapply(a, function(ai) sum(w * (ss <= ai)) / sum(w))
}


K1 <- function(entry, times, event, cc = 1, gamm = 0.25) {
  Q <- survfit(Surv(times - entry, 1 - event) ~ 1)
  qs <- summary(Q); Qhat <- qs$surv; tc <- qs$time
  Hhat <- c(0, H(sort(entry), times, entry, event, cc, gamm))
  dH <- diff(Hhat)
  f <- stepfun(tc, c(1,Qhat))
  ss <- sort(entry)
  sapply(seq_along(times), function(i) {
    at <- which(ss <= times[i])
    sum(f(times[i] - ss[at]) * dH[at])
  })
}




## weights where distribution function of L is calculated using the reverse time method 
K_conditional_rev1 <- function(times, event, entry, Z1, Z2, nint = 500, cc = 1, gamm = 0.25) {
  nn <- length(times)
  
  fit_S_D <- coxph(Surv(times - entry, 1 - event) ~ Z2, x = T)
  chz_S_D <- basehaz(fit_S_D, centered = FALSE)
  chz_S_D_func <- stepfun(x = chz_S_D$time, y = c(0, chz_S_D$hazard))
  S_D_lp <- c(Z2 %*% coef(fit_S_D))
  
  if (all(is.na(S_D_lp))) S_D_lp <- rep(0, length(S_D_lp))
  
  L2 <- seq(min(entry), max(entry) + 1e-4, length.out = nint + 1)
  Lint <- (L2[nint + 1] - L2[1]) / nint
  ## mid points of the intervals
  L1 <- L2[1:nint] + 0.5 * diff(L2)
  nL <- length(L1)
  
  Ti_L1j <- outer(times, L1, function(x, y) x - y)
  chz_S_D_Ti_L1j <- matrix(chz_S_D_func(Ti_L1j), ncol = nL)
  S_D_Ti_L1j <- exp(-chz_S_D_Ti_L1j * exp(S_D_lp))
  
  S_D_Ti_Li <- exp(-chz_S_D_func(times - entry) * exp(S_D_lp))
  S_D_Ti_Li <- pmax(S_D_Ti_Li, 1e-3)
  tau <- max(times) + 0.1
  rentry <- (tau - entry)[event == 1]
  rtimes <- (tau - times)[event == 1]
  
  L_wts <- 1 / S_D_Ti_Li[event == 1]
  fit_L <- coxph(Surv(time = rtimes, time2 = rentry, event = rep(1, sum(event))) ~ Z1[event == 1,],
                 weights = L_wts)
  lp_L <- c(Z1 %*% coef(fit_L))
  
  # chz_L_Z <- basehaz(fit_L, centered = F)
  # chz_L_L1_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = T)(tau - (L1 + Lint / 2))
  # chz_L_L1n_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = F)(tau - (L1 - Lint / 2))
  
  chz_L_Z <- basehaz_ltrc_ly(fit_L, cc = cc, gamm = gamm)
  chz_L_L1_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = T)(tau - (L1 + Lint / 2))
  chz_L_L1n_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = F)(tau - (L1 - Lint / 2))
  
  dF_L_L1j_Zi <- exp(-exp(lp_L) %o% chz_L_L1_Zi) - exp(-exp(lp_L) %o% chz_L_L1n_Zi)
  
  sel <- outer(times, L1, function(x, y) as.integer(x > y))
  
  K_Ti_Zi <- rowSums(S_D_Ti_L1j * dF_L_L1j_Zi * sel) 
  
  return(K_Ti_Zi)
}

K_conditional_tstar_rev1 <- function(times, event, entry, Z1, Z2, tstar = NULL, nint = 500,
                                     cc = 1, gamm = 0.25) {
  nn <- length(times)
  
  fit_S_D <- coxph(Surv(times - entry, 1 - event) ~ Z2, x = T)
  chz_S_D <- basehaz(fit_S_D, centered = FALSE)
  chz_S_D_func <- stepfun(x = chz_S_D$time, y = c(0, chz_S_D$hazard))
  S_D_lp <- c(Z2 %*% coef(fit_S_D))
  
  if (all(is.na(S_D_lp))) S_D_lp <- rep(0, length(S_D_lp))
  
  ## interval cutoffs
  L2 <- seq(min(entry), max(entry) + 1e-4, length.out = nint + 1)
  Lint <- (L2[nint + 1] - L2[1]) / nint
  ## mid points of the intervals
  L1 <- L2[1:nint] + 0.5 * diff(L2)
  nL <- length(L1)
  
  tstar_L1j <- outer(rep(tstar, length(times)), L1, function(x, y) x - y)
  chz_S_D_tstar_L1j <- matrix(chz_S_D_func(tstar_L1j), ncol = nL)
  S_D_tstar_L1j <- exp(-chz_S_D_tstar_L1j * exp(S_D_lp))
  
  S_D_Ti_Li <- exp(-chz_S_D_func(times - entry) * exp(S_D_lp))
  S_D_Ti_Li <- pmax(S_D_Ti_Li, 1e-3)
  tau <- max(times) + 0.1
  rentry <- (tau - entry)[event == 1]
  rtimes <- (tau - times)[event == 1]
  
  L_wts <- 1 / S_D_Ti_Li[event == 1]
  fit_L <- coxph(Surv(time = rtimes, time2 = rentry, event = rep(1, sum(event))) ~ Z1[event == 1,],
                 weights = L_wts)
  lp_L <- c(Z1 %*% coef(fit_L))
  
  # chz_L_Z <- basehaz(fit_L, centered = F)
  # chz_L_L1_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = T)(tau - (L1 + Lint / 2))
  # chz_L_L1n_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$hazard), right = F)(tau - (L1 - Lint / 2))
  
  chz_L_Z <- basehaz_ltrc_ly(fit_L, cc = cc, gamm = gamm)
  chz_L_L1_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = T)(tau - (L1 + Lint / 2))
  chz_L_L1n_Zi <- stepfun(x = chz_L_Z$time, y = c(0, chz_L_Z$cumhaz), right = F)(tau - (L1 - Lint / 2))
  
  
  dF_L_L1j_Zi <- exp(-exp(lp_L) %o% chz_L_L1_Zi) - exp(-exp(lp_L) %o% chz_L_L1n_Zi)
  
  sel <- outer(rep(tstar, length(times)), L1, function(x, y) as.integer(x > y))
  
  K_Ti_Zi <- rowSums(S_D_tstar_L1j * dF_L_L1j_Zi * sel)
  
  return(K_Ti_Zi)
}


roc_ipw_ltrc_a1_v1 <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25, n_marker = 1000) {
  
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    l_at_risk <- rowSums(outer(entry, entry, function(x, y) y < x) *
                           outer(entry, times, function(x, y) y >= x))
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  
  Khat <- K1(entry, times, event, cc, gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    
    ll <- as.integer(times <= tstar & event == 1 & times > t.min) / Khat
    rr <- as.integer(times > tstar & event == 1) / Khat
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum((as.integer(marker >= cc)) * ll) / sum(ll)
      sp[ci] <- sum((as.integer(marker < cc)) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  return(roc_list)
}

roc_ipw_ltrc_a2_v1 <- function(out_times, times, marker, event, entry, 
                               Z1, Z2, nint = 500, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25, n_marker = 1000) {
  
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    l_at_risk <- rowSums(outer(entry, entry, function(x, y) y < x) *
                           outer(entry, times, function(x, y) y >= x))
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  Khat <- K_conditional_rev1(times, event, entry, Z1, Z2, nint, cc, gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    
    ll <- as.integer(times <= tstar & event == 1 & times > t.min) / Khat
    rr <- as.integer(times > tstar & event == 1) / Khat
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum(as.integer(marker >= cc) * ll) / sum(ll)
      sp[ci] <- sum(as.integer(marker < cc) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  
  return(roc_list)
}



roc_ipw_ltrc_a1_v2 <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25, n_marker = 1000) {
  
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    l_at_risk <- rowSums(outer(entry, entry, function(x, y) y < x) *
                           outer(entry, times, function(x, y) y >= x))
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  nn <- length(times)
  Khat <- K1(entry, times, event, cc = cc, gamm = gamm)
  
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    ll <- as.integer(times <= tstar & event == 1 & times > t.min) / Khat
    rr <- as.integer(times > tstar & entry < tstar) 
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum((as.integer(marker >= cc)) * ll) / sum(ll)
      sp[ci] <- sum((as.integer(marker < cc)) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  return(roc_list)
}



roc_ipw_ltrc_a2_v2 <- function(out_times, times, marker, event, entry, 
                               Z1, Z2, nint = 500, trim = T, trim_lb = 0.01,
                               cc = 1, gamm = 0.25, t.min = 0, auto.t.min = T,
                               cc_t = 1, gamm_t = 0.25, n_marker = 1000) {
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  if (auto.t.min) { ## automatically select the lowest T to be counted
    ## number at risk at the entry times (since the at risk set can only increase at the support of L)
    l_at_risk <- rowSums(outer(entry, entry, function(x, y) y < x) *
                           outer(entry, times, function(x, y) y >= x))
    t.min <- min(entry[which(l_at_risk > cc_t * length(times) ^ gamm_t)])
  }
  
  nn <- length(times)
  
  Khat <- K_conditional_rev1(times, event, entry, Z1, Z2, nint, cc = cc, gamm = gamm)
  if (trim == T) {
    Khat <- pmax(Khat, trim_lb, na.rm = T)
  }
  
  
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    K_tstar_Zi <- K_conditional_tstar_rev1(times, event, entry, Z1, Z2, tstar,
                                           cc = cc, gamm = gamm)
    
    if (trim == T) {
      K_tstar_Zi <- pmax(K_tstar_Zi, trim_lb, na.rm = T)
    }
    
    ll <- as.integer(times <= tstar & event == 1  & times > t.min) / Khat
    rr <- as.integer(times > tstar & entry < tstar) / K_tstar_Zi
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum(as.integer(marker >= cc) *ll) / sum(ll)
      sp[ci] <- sum(as.integer(marker < cc) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_list[[jj]] <- list(roc_curve = unique(data.frame(sensitivity = c(1, sen, 0), 
                                                         specificity = c(0, sp, 1))))
    
  }
  
  return(roc_list)
}



roc_linp_ltrc_a1 <- function(out_times, times, marker, event, entry, trim = T, trim_lb = 0.001,
                           n_marker = 1000, cc = 1, gamm = 0.25) {
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  nn <- length(times)
  # km <- survfit(Surv(time = entry, time2 = times, event = event) ~ 1, timefix = T)
  # kms <- summary(km)
  kms <- km_ltrc_ly(time = times, event = event, entry = entry, cc = cc, gamm = gamm)
  ntimes <- length(kms$time)
  # survival function at time
  survfunc_t <- stepfun(x = kms$time, y = c(1, kms$surv), right = F)
  # survival function at time-
  survfunc_tn <- stepfun(x = kms$time, y = c(1, kms$surv), right = T)
  ## surv_T: survival function at time, surv_T_xn: survival function at time-
  
  surv_tn <- survfunc_tn(times)
  
  
  R_t <- 1:nn * NA
  for (i in 1:nn) {
    R_t[i] <- mean(times >= times[i] & entry < times[i])
  }
  
  if (trim == T){
    R_t <- pmax(R_t, trim_lb)
  }
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    surv_tstar <- survfunc_t(tstar)
    
    sen <- sp <- marker_seq * NA
    
    # ll <- event * surv_tn * as.integer(times <= tstar) / R_t
    # rr <- event * surv_tn * as.integer(times > tstar) / R_t
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      
      F_Ti_Xi <- mean(as.integer(event == 1 & times <= tstar & marker <= cc) * surv_tn / R_t)
      sen[ci] <- 1 - F_Ti_Xi / (1 - surv_tstar)
      sp[ci] <- mean(marker < cc & times > tstar & entry < tstar) / 
        mean(times > tstar & entry < tstar)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_curve <- unique(data.frame(sensitivity = c(1, sen, 0), 
                                   specificity = c(0, sp, 1))) %>% 
      arrange(specificity)
    
    auc <- with(roc_curve, sum(diff(sp) * (sen[-1] - 0.5 * diff(sen))))
    
    roc_list[[jj]] <- list(roc_curve = roc_curve, auc = auc)
    
  }
  return(roc_list)
}


roc_reg_ltrc_a2 <- function(out_times, times, marker, event, entry, Z2, 
                            trim = T, tol = 0.01,
                            n_marker = 1000, cc = 1, gamm = 0.25) {
  marker_seq <- make_marker_seq(marker, n_marker)
  
  roc_list <- vector("list", length(out_times))
  
  nn <- length(times)
  modelT <- coxph(Surv(time = entry, time2 = times, event = event) ~ Z2)
  chzT <- basehaz(modelT, centered = FALSE) ## cumulative hazard
  chzT_func <- stepfun(x = chzT$time, y = c(0, chzT$hazard))
  
  # chzT <- basehaz_ltrc_ly(obj = modelT, cc = cc, gamm = gamm)
  # chzT_func <- stepfun(x = chzT$time, y = c(0, chzT$cumhaz))
  
  ## cumulative hazard function of T evaluated at L
  chz_T_L <- chzT_func(entry)
  
  lp_T <- c(Z2 %*% coef(modelT)) ## linear predictor for Cox model
  
  if (all(is.na(lp_T))) lp_T <- rep(0, length(lp_T))
  
  
  ## survival function of T evaluated at L
  surv_T_L <- exp(-chz_T_L * exp(lp_T))
  
  
  ## trim the estimated survival function for stability
  
  if (trim == T) {
    surv_T_L <- pmax(surv_T_L, tol, na.rm = T)
  }
  
  roc_list <- vector("list", length(out_times))
  
  for (jj in seq_along(out_times)) {
    tstar <- out_times[jj]
    
    ## cumulative hazard function of T evaluated at tstar
    chz_T_tstar <- chzT_func(tstar)
    
    ## survival function of T evaluated at L
    surv_T_tstar <- exp(-chz_T_tstar * exp(lp_T))
    
    
    ll <- (1 - surv_T_tstar) / surv_T_L
    rr <- surv_T_tstar / surv_T_L
    
    sen <- sp <- marker_seq * NA
    
    for (ci in seq_along(marker_seq)) {
      cc <- marker_seq[ci]
      sen[ci] <- sum(as.integer(marker >= cc) * ll) / sum(ll)
      sp[ci] <- sum(as.integer(marker < cc) * rr) / sum(rr)
      
      if (ci > 1) {
        sen[ci] <- pmin(sen[ci], sen[ci - 1])
        sp[ci] <- pmax(sp[ci], sp[ci - 1])
      }
    }
    
    roc_curve <- unique(data.frame(sensitivity = c(1, sen, 0), 
                                   specificity = c(0, sp, 1)))
    
    auc <- with(roc_curve, sum(diff(sp) * (sen[-1] - 0.5 * diff(sen))))
    
    roc_list[[jj]] <- list(roc_curve = roc_curve, auc = auc)
  }
  return(roc_list)
}

