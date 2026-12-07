# =============================================================================
# 01_imputation_and_baseline_cox.R
# Core workflow:
#   1. Multiple imputation of missing baseline covariates (MICE, m = 5, PMM)
#   2. Multivariable baseline Cox models for Year-1 eGFR-CV & residual eGFR-CV
#   3. Proportional hazards check (Schoenfeld residuals)
#   4. Joint baseline eGFR-CV x eGFR slope (2x2) and multiplicative interaction
#
# Expected input: `baseline_df` (one row per participant, N = 1,586) containing:
#   patient_id, time, event, CV_y1, resCV_y1, slope_y1, n1,
#   sex_male, age0, bmi, dm, ta_egfr, ta_utp, ta_alb, ta_map, ta_hema,
#   M1, E1, S1, T_score, C_score,
#   use_RASB_0, use_a_blocker_0, use_b_blocker_0, use_CCB_0, use_Diuretic_0,
#   use_Steroid_0, use_IS_0, use_HCQ_0, use_SGLT2_0
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(survival)
  library(mice)
})

# ---- Rubin's rules pooling ----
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

# ---- 1. Multiple imputation (MICE, m = 5) ----
run_mice <- function(baseline_df, seed = 20261026) {
  pred <- make.predictorMatrix(baseline_df)
  no_pred <- c("patient_id", "CV_y1", "resCV_y1", "slope_y1", "n1", "ta_egfr")
  pred[, intersect(no_pred, names(baseline_df))] <- 0

  meth <- make.method(baseline_df)
  meth[] <- ""
  for (v in c("ta_utp", "ta_alb", "ta_map", "ta_hema", "bmi")) {
    if (v %in% names(baseline_df) && any(is.na(baseline_df[[v]]))) {
      meth[v] <- "pmm"
    }
  }

  set.seed(seed)
  mice(baseline_df, m = 5, maxit = 20, method = meth, predictorMatrix = pred,
       printFlag = FALSE, seed = seed)
}

prep_baseline <- function(d, cuts_cv, cuts_rescv) {
  d %>%
    mutate(
      CV_t = cut(CV_y1, c(-Inf, cuts_cv, Inf),
                 labels = c("T1 (Low)", "T2 (Middle)", "T3 (High)"),
                 include.lowest = TRUE),
      resCV_t = cut(resCV_y1, c(-Inf, cuts_rescv, Inf),
                    labels = c("T1 (Low)", "T2 (Middle)", "T3 (High)"),
                    include.lowest = TRUE),
      egfr0 = as.numeric(ta_egfr),
      utp0 = as.numeric(ta_utp),
      alb0 = as.numeric(ta_alb),
      map0 = as.numeric(ta_map),
      hema0 = factor(if_else(ta_hema >= 100, ">=100", "<100"),
                     levels = c("<100", ">=100")),
      slope0 = as.numeric(slope_y1),
      bmi = as.numeric(bmi),
      n1 = as.numeric(n1),
      time = pmax(as.numeric(time), 1e-6)
    )
}

# ---- 2. Baseline Cox models & Schoenfeld PH test ----
V_base <- paste(
  "sex_male + age0 + bmi + dm + egfr0 + utp0 + alb0 + map0 + hema0",
  "slope0 + M1 + E1 + S1 + T_score + C_score + n1",
  sep = " + "
)

fit_baseline_cox <- function(imp, cuts_cv, cuts_rescv, exposure = c("CV_t", "resCV_t")) {
  exposure <- match.arg(exposure)
  fits <- lapply(seq_len(imp$m), function(i) {
    d <- prep_baseline(complete(imp, i), cuts_cv, cuts_rescv)
    fit <- coxph(as.formula(paste("Surv(time, event) ~", exposure, "+", V_base)),
                 data = d, ties = "efron")
    d$expo_ord <- as.numeric(d[[exposure]])
    fit_tr <- coxph(as.formula(paste("Surv(time, event) ~ expo_ord +", V_base)),
                    data = d, ties = "efron")
    terms <- grep(paste0("^", exposure), names(coef(fit)), value = TRUE)
    zph <- cox.zph(fit)$table
    list(
      est = coef(fit)[terms],
      se = sqrt(diag(vcov(fit)))[terms],
      tr_est = unname(coef(fit_tr)["expo_ord"]),
      tr_se = unname(sqrt(diag(vcov(fit_tr)))["expo_ord"]),
      ph_p = unname(zph[exposure, "p"])
    )
  })

  terms <- names(fits[[1]]$est)
  res <- bind_rows(lapply(terms, function(tm) {
    p <- pool_rubin(sapply(fits, function(x) x$est[[tm]]),
                    sapply(fits, function(x) x$se[[tm]]))
    tibble(term = tm, HR = p["HR"], lo = p["lo"], hi = p["hi"], p = p["p"])
  }))
  tr <- pool_rubin(sapply(fits, `[[`, "tr_est"), sapply(fits, `[[`, "tr_se"))
  list(estimates = res, p_trend = unname(tr["p"]),
       ph_p_median = median(sapply(fits, `[[`, "ph_p")))
}

# ---- 3. Joint baseline eGFR-CV x slope (2x2) & interaction ----
V_no_slope <- paste(
  "sex_male + age0 + bmi + dm + egfr0 + utp0 + alb0 + map0 + hema0",
  "M1 + E1 + S1 + T_score + C_score + n1",
  sep = " + "
)

fit_cv_slope_joint <- function(imp, cuts_cv, cuts_rescv) {
  cell_levels <- c(
    "Non-high CV, slope >= -1",
    "Non-high CV, slope < -1",
    "High CV, slope >= -1",
    "High CV, slope < -1"
  )

  fits <- lapply(seq_len(imp$m), function(i) {
    d <- prep_baseline(complete(imp, i), cuts_cv, cuts_rescv) %>%
      mutate(
        var_high = as.integer(CV_t == "T3 (High)"),
        slope_steep = as.integer(slope0 < -1),
        cell = factor(case_when(
          var_high == 0L & slope_steep == 0L ~ cell_levels[1],
          var_high == 0L & slope_steep == 1L ~ cell_levels[2],
          var_high == 1L & slope_steep == 0L ~ cell_levels[3],
          var_high == 1L & slope_steep == 1L ~ cell_levels[4]
        ), levels = cell_levels)
      )
    fit_cell <- coxph(as.formula(paste("Surv(time, event) ~ cell +", V_no_slope)),
                      data = d, ties = "efron")
    fit_int <- coxph(as.formula(paste("Surv(time, event) ~ var_high * slope_steep +", V_no_slope)),
                     data = d, ties = "efron")
    terms <- grep("^cell", names(coef(fit_cell)), value = TRUE)
    list(
      est = coef(fit_cell)[terms],
      se = sqrt(diag(vcov(fit_cell)))[terms],
      int_est = unname(coef(fit_int)["var_high:slope_steep"]),
      int_se = unname(sqrt(diag(vcov(fit_int)))["var_high:slope_steep"])
    )
  })

  terms <- names(fits[[1]]$est)
  res <- bind_rows(lapply(terms, function(tm) {
    p <- pool_rubin(sapply(fits, function(x) x$est[[tm]]),
                    sapply(fits, function(x) x$se[[tm]]))
    tibble(category = sub("^cell", "", tm), HR = p["HR"], lo = p["lo"], hi = p["hi"], p = p["p"])
  }))
  pint <- pool_rubin(sapply(fits, `[[`, "int_est"), sapply(fits, `[[`, "int_se"))
  list(estimates = res, p_interaction = unname(pint["p"]))
}

# ---- Example invocation (requires user-supplied `baseline_df`) ----
# imp <- run_mice(baseline_df)
# cuts_cv <- quantile(baseline_df$CV_y1, c(1 / 3, 2 / 3), na.rm = TRUE)
# cuts_rescv <- quantile(baseline_df$resCV_y1, c(1 / 3, 2 / 3), na.rm = TRUE)
# res_cv <- fit_baseline_cox(imp, cuts_cv, cuts_rescv, "CV_t")
# res_rescv <- fit_baseline_cox(imp, cuts_cv, cuts_rescv, "resCV_t")
# res_joint <- fit_cv_slope_joint(imp, cuts_cv, cuts_rescv)
