# =============================================================================
# 02_time_updated_msm.R
# Core workflow:
#   1. Annual-window period-specific tertiles for eGFR-CV / residual eGFR-CV
#   2. Censoring after two consecutive missing windows (primary LOCF) or at
#      first missing window (complete-case sensitivity)
#   3. One-window lagged stabilized IPTW (nnet::multinom) & IPCW (ipw::ipwtm)
#   4. Weight truncation (1st/99th primary; 5th/95th sensitivity)
#   5. Weighted Cox MSM with cluster-robust SEs pooled across MICE (m = 5)
#
# Expected inputs:
#   - `annual_panel`: long person-year table (patient_id, Year, CV_eGFR, res_cv,
#     slope_eGFR_year, mean_eGFR, n_egfr, TA_UTP, TA_MAP, TA_ALB, TA_hematuria_uL,
#     use_RASB, use_a_blocker, use_b_blocker, use_CCB, use_Diuretic,
#     use_Steroid, use_IS, use_HCQ, use_SGLT2, event_composite, cens)
#   - `imp`: mice mids object from 01_imputation_and_baseline_cox.R
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(survival)
  library(nnet)
  library(ipw)
  library(mice)
})

TERT_LEVELS <- c("T1 (Low)", "T2 (Middle)", "T3 (High)")

V_MSM <- paste(
  "sex_male + age0 + bmi + dm + egfr0 + utp0 + alb0 + map0 + hema0 + slope0",
  "M1 + E1 + S1 + T_score + C_score + n1",
  "use_RASB_0 + use_a_blocker_0 + use_b_blocker_0 + use_CCB_0 + use_Diuretic_0",
  "use_Steroid_0 + use_IS_0 + use_HCQ_0 + use_SGLT2_0",
  sep = " + "
)

L_MSM <- paste(
  "utp_prev + mean_egfr_prev + map_prev + alb_prev + hema_prev + n_egfr_prev + slope_prev",
  "rasb_prev + a_blocker_prev + b_blocker_prev + ccb_prev + diuretic_prev",
  "steroid_prev + is_rx_prev + hcq_prev + sglt2_prev",
  sep = " + "
)

pool_rubin <- function(est, se) {
  m <- length(est)
  qbar <- mean(est)
  ubar <- mean(se^2)
  b <- if (m > 1) var(est) else 0
  if (is.na(b) || b == 0) {
    tv <- ubar
    z <- qnorm(0.975)
    return(c(HR = exp(qbar), lo = exp(qbar - z * sqrt(tv)),
             hi = exp(qbar + z * sqrt(tv)),
             p = 2 * pnorm(-abs(qbar / sqrt(tv)))))
  }
  tv <- ubar + (1 + 1 / m) * b
  df <- (m - 1) * (1 + ubar / ((1 + 1 / m) * b))^2
  tc <- qt(0.975, df)
  c(HR = exp(qbar), lo = exp(qbar - tc * sqrt(tv)),
    hi = exp(qbar + tc * sqrt(tv)),
    p = 2 * pt(-abs(qbar / sqrt(tv)), df))
}

# ---- 1. Censoring rules & period-specific tertiles ----
censor_two_miss <- function(pan, col) {
  pan <- pan %>% arrange(patient_id, Year)
  bind_rows(lapply(split(pan, pan$patient_id), function(x) {
    r <- rle(is.na(x[[col]]))
    ends <- cumsum(r$lengths)
    starts <- ends - r$lengths + 1
    two <- which(r$values & r$lengths >= 2)
    if (length(two) > 0) {
      cy <- x$Year[starts[two[1]]]
      x$cens <- 0L
      x$cens[x$Year == cy] <- as.integer(x$event_composite[x$Year == cy] == 0L)
      x <- x[x$Year <= cy, , drop = FALSE]
    }
    x
  }))
}

censor_first_miss <- function(pan, col) {
  pan <- pan %>% arrange(patient_id, Year)
  bind_rows(lapply(split(pan, pan$patient_id), function(x) {
    miss <- which(is.na(x[[col]]))
    if (length(miss) > 0) {
      cy <- x$Year[miss[1]]
      x$cens <- 0L
      x$cens[x$Year == cy] <- as.integer(x$event_composite[x$Year == cy] == 0L)
      x <- x[x$Year <= cy, , drop = FALSE]
      x <- x %>% filter(!(Year == cy & is.na(.data[[col]])))
    }
    x
  }))
}

period_breaks <- function(pan, cont_col, y1_cuts) {
  pan %>%
    group_by(Year) %>%
    summarise(
      q1 = quantile(.data[[cont_col]], 1 / 3, na.rm = TRUE),
      q2 = quantile(.data[[cont_col]], 2 / 3, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      q1 = if_else(Year == 1 | !is.finite(q1) | q1 >= q2, y1_cuts[1], q1),
      q2 = if_else(Year == 1 | !is.finite(q2) | q1 >= q2, y1_cuts[2], q2)
    )
}

build_period_panel <- function(pan, cont_col, y1_cuts, complete_case = FALSE) {
  br_year <- period_breaks(pan, cont_col, y1_cuts)
  pan <- if (complete_case) censor_first_miss(pan, cont_col) else censor_two_miss(pan, cont_col)
  if (!complete_case) {
    pan <- pan %>%
      group_by(patient_id) %>%
      arrange(Year) %>%
      tidyr::fill(
        !!cont_col, slope_eGFR_year, mean_eGFR, n_egfr,
        TA_UTP, TA_MAP, TA_ALB, TA_hematuria_uL,
        use_RASB, use_a_blocker, use_b_blocker, use_CCB, use_Diuretic,
        use_Steroid, use_IS, use_HCQ, use_SGLT2,
        .direction = "down"
      ) %>%
      ungroup()
  }
  bind_rows(lapply(split(pan, pan$Year), function(x) {
    br <- br_year %>% filter(Year == x$Year[1])
    x$expo_t <- cut(x[[cont_col]], c(-Inf, br$q1, br$q2, Inf),
                    labels = TERT_LEVELS, include.lowest = TRUE)
    x
  })) %>% arrange(patient_id, Year)
}

# ---- 2. One-window lagged design ----
prep_lagged_df <- function(pan_t, mi_i, fill_L = TRUE) {
  df <- pan_t %>%
    left_join(mi_i, by = "patient_id") %>%
    arrange(patient_id, Year) %>%
    group_by(patient_id) %>%
    mutate(
      TA_ALB = if_else(Year == 1 & is.na(TA_ALB), alb0, TA_ALB),
      TA_UTP = if_else(Year == 1 & is.na(TA_UTP), utp0, TA_UTP),
      TA_MAP = if_else(Year == 1 & is.na(TA_MAP), map0, TA_MAP)
    ) %>%
    ungroup()
  if (fill_L) df <- df %>% tidyr::fill(TA_ALB, TA_UTP, TA_MAP, .direction = "down")

  d <- df %>%
    arrange(patient_id, Year) %>%
    mutate(
      ID = as.character(patient_id),
      hema = factor(case_when(
        is.na(TA_hematuria_uL) ~ "Missing",
        TA_hematuria_uL >= 100 ~ ">=100",
        TRUE ~ "<100"
      ), levels = c("<100", ">=100", "Missing")),
      utp = as.numeric(TA_UTP), mean_egfr = as.numeric(mean_eGFR),
      map = as.numeric(TA_MAP), alb = as.numeric(TA_ALB),
      n_egfr = as.numeric(n_egfr), slope = as.numeric(slope_eGFR_year),
      rasb = as.integer(use_RASB == 1L), a_blocker = as.integer(use_a_blocker == 1L),
      b_blocker = as.integer(use_b_blocker == 1L), ccb = as.integer(use_CCB == 1L),
      diuretic = as.integer(use_Diuretic == 1L), steroid = as.integer(use_Steroid == 1L),
      is_rx = as.integer(use_IS == 1L), hcq = as.integer(use_HCQ == 1L),
      sglt2 = as.integer(use_SGLT2 == 1L),
      exposure = factor(expo_t, levels = TERT_LEVELS),
      event = as.integer(event_composite == 1L),
      cens_f = factor(as.integer(cens == 1L), levels = c("0", "1"))
    ) %>%
    group_by(ID) %>%
    mutate(
      exposure_lag = lag(exposure),
      exposure_lag2 = lag(exposure_lag),
      across(c(utp, mean_egfr, map, alb, hema, n_egfr, slope,
               rasb, a_blocker, b_blocker, ccb, diuretic,
               steroid, is_rx, hcq, sglt2), ~ lag(.x), .names = "{.col}_prev")
    ) %>%
    ungroup() %>%
    filter(Year >= 2) %>%
    mutate(
      obs = as.integer(Year - 1L),
      t0 = as.numeric(obs),
      t1 = as.numeric(obs + 1L),
      exposure_lag = factor(as.character(exposure_lag), levels = TERT_LEVELS),
      exposure_lag2 = factor(if_else(is.na(exposure_lag2), "Pre", as.character(exposure_lag2)),
                             levels = c("Pre", TERT_LEVELS))
    )
  as.data.frame(d[complete.cases(d[, all.vars(as.formula(paste("~ exposure_lag + exposure_lag2 +", V_MSM, "+", L_MSM, "+ cens_f + t0 + t1 + event")))]), ])
}

# ---- 3. Stabilized IPTW x IPCW & truncation ----
add_msm_weights <- function(df, trunc = c(0.01, 0.99)) {
  f_num <- as.formula(paste("exposure_lag ~ exposure_lag2 +", V_MSM))
  f_den <- as.formula(paste("exposure_lag ~ exposure_lag2 +", L_MSM, "+", V_MSM))
  f_num_c <- as.formula(paste("~ exposure_lag2 +", V_MSM))
  f_den_c <- as.formula(paste("~ exposure_lag2 +", L_MSM, "+", V_MSM))

  fit_num <- multinom(f_num, data = df, trace = FALSE)
  fit_den <- multinom(f_den, data = df, trace = FALSE)
  pn <- predict(fit_num, newdata = df, type = "probs")
  pd <- predict(fit_den, newdata = df, type = "probs")
  idx <- match(as.character(df$exposure_lag), colnames(pn))

  df$iptw <- ave(pn[cbind(seq_len(nrow(df)), idx)] / pd[cbind(seq_len(nrow(df)), idx)],
                 df$ID, FUN = cumprod)

  ipcw <- do.call(ipwtm, list(
    exposure = quote(cens_f), family = "binomial", link = "logit",
    numerator = f_num_c, denominator = f_den_c,
    id = "ID", tstart = quote(t0), timevar = quote(t1),
    trunc = NULL, type = "cens", data = df
  ))

  df$w_raw <- df$iptw * ipcw$ipw.weights
  q <- quantile(df$w_raw, trunc, na.rm = TRUE)
  df$w <- pmin(pmax(df$w_raw, q[1]), q[2])
  df
}

# ---- 4. Fit weighted Cox MSM across MICE imputations ----
fit_msm_pooled <- function(annual_panel, imp, cont_col = c("CV_eGFR", "res_cv"),
                           y1_cuts, trunc = c(0.01, 0.99), complete_case = FALSE) {
  cont_col <- match.arg(cont_col)
  pan_t <- build_period_panel(annual_panel, cont_col, y1_cuts, complete_case = complete_case)

  fits <- lapply(seq_len(imp$m), function(i) {
    mi_i <- complete(imp, i) %>%
      transmute(
        patient_id, age0 = as.numeric(age0), sex_male = as.integer(sex_male),
        bmi = as.numeric(bmi), dm = as.integer(dm),
        egfr0 = as.numeric(ta_egfr), utp0 = as.numeric(ta_utp),
        alb0 = as.numeric(ta_alb), map0 = as.numeric(ta_map),
        hema0 = factor(if_else(ta_hema >= 100, ">=100", "<100"), levels = c("<100", ">=100")),
        slope0 = as.numeric(slope_y1), n1 = as.numeric(n1),
        M1, E1, S1, T_score, C_score,
        use_RASB_0, use_a_blocker_0, use_b_blocker_0, use_CCB_0, use_Diuretic_0,
        use_Steroid_0, use_IS_0, use_HCQ_0, use_SGLT2_0
      )
    df <- prep_lagged_df(pan_t, mi_i, fill_L = !complete_case)
    df <- add_msm_weights(df, trunc = trunc)
    fit <- coxph(Surv(t0, t1, event) ~ exposure_lag + cluster(ID), data = df, weights = w)
    fit_tr <- coxph(Surv(t0, t1, event) ~ as.numeric(exposure_lag) + cluster(ID), data = df, weights = w)
    terms <- grep("^exposure_lag", names(coef(fit)), value = TRUE)
    list(
      est = coef(fit)[terms],
      se = sqrt(diag(vcov(fit)))[terms],
      tr_est = unname(coef(fit_tr)[1]),
      tr_se = unname(sqrt(diag(vcov(fit_tr)))[1])
    )
  })

  terms <- names(fits[[1]]$est)
  res <- bind_rows(lapply(terms, function(tm) {
    p <- pool_rubin(sapply(fits, function(x) x$est[[tm]]),
                    sapply(fits, function(x) x$se[[tm]]))
    tibble(term = tm, HR = p["HR"], lo = p["lo"], hi = p["hi"], p = p["p"])
  }))
  tr <- pool_rubin(sapply(fits, `[[`, "tr_est"), sapply(fits, `[[`, "tr_se"))
  list(estimates = res, p_trend = unname(tr["p"]))
}

# ---- Example invocation (requires user-supplied `annual_panel` & `imp`) ----
# y1_cuts_cv <- quantile(annual_panel$CV_eGFR[annual_panel$Year == 1], c(1 / 3, 2 / 3), na.rm = TRUE)
# y1_cuts_res <- quantile(annual_panel$res_cv[annual_panel$Year == 1], c(1 / 3, 2 / 3), na.rm = TRUE)
# primary_cv <- fit_msm_pooled(annual_panel, imp, "CV_eGFR", y1_cuts_cv, trunc = c(0.01, 0.99))
# primary_res <- fit_msm_pooled(annual_panel, imp, "res_cv", y1_cuts_res, trunc = c(0.01, 0.99))
# sens_5pct_cv <- fit_msm_pooled(annual_panel, imp, "CV_eGFR", y1_cuts_cv, trunc = c(0.05, 0.95))
# sens_cc_cv <- fit_msm_pooled(annual_panel, imp, "CV_eGFR", y1_cuts_cv, complete_case = TRUE)
