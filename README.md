# Analysis Code: Visit-to-Visit eGFR Variability and Kidney Disease Progression in IgAN

This repository contains the core statistical analysis scripts for:

> **Visit-to-Visit eGFR Variability and Kidney Disease Progression in IgA Nephropathy** (*Clinical Kidney Journal*)

## Files

- `01_imputation_and_baseline_cox.R` — Multiple imputation by chained equations (MICE, *m* = 5), baseline multivariable Cox proportional hazards models (eGFR-CV and residual eGFR-CV tertiles), Schoenfeld residual tests, and baseline eGFR-CV × eGFR slope joint/interaction models pooled with Rubin's rules.
- `02_time_updated_msm.R` — Time-updated marginal structural models (MSMs) with period-specific tertiles, one-window lag, censoring after two consecutive missing windows (and complete-case sensitivity), stabilized IPTW (`nnet::multinom`) and IPCW (`ipw::ipwtm`), 1st/99th and 5th/95th percentile weight truncation, weighted Cox models with cluster-robust standard errors, and Rubin's rules pooling.

## Requirements

- R 4.2.0 or later
- Packages: `dplyr`, `tidyr`, `survival`, `nnet`, `ipw`, `mice`

## Data Availability

Individual-level patient data are not included in this repository to protect participant confidentiality. De-identified datasets are available from the corresponding author upon reasonable request. The scripts expect pre-constructed analysis data frames (`baseline_df` and `annual_panel`) with the variable names documented at the top of each script.
