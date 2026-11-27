# Reproducing the natural-spline analysis

No participant-level data are included. Obtain authorized A4/LEARN inputs from the data custodians. The provided script starts from the raw harmonized baseline file and a supplied PACC longitudinal file; it does not reproduce the upstream extraction from the original parent-study database.

Run with R 4.6.1 and dplyr, readr, nlme, ggplot2, patchwork installed:

```sh
Rscript natural_spline_analysis.R /path/to/authorized/input /path/to/local/results
```

Required inputs are `01_dual_axis_master_raw.csv` (one row per bid; bid, substudy, age, sex, education, apoe4, amyloid_cont, hoc, ptau217, mittfl) and `02_pacc_long.csv` (bid, pacc, time_years). Raw baseline predictors are joined by bid. No imputation or quadratic fixed time effects are used. Scaling is observation-weighted to reproduce the prior primary analysis and is held fixed across sensitivity and deletion fits. Time uses splines::ns with df=3, random effects are intercept and linear time slope, and estimation is ML. Figure curves are conditional fixed-effect means with pointwise 95% confidence intervals.

The script uses two worker processes for the 1,111 participant-deletion fits. Generated RDS objects contain analysis records and must remain in the authorized local environment. Only aggregate CSV results and rendered figures are intended for sharing after checking parent-study data-use terms. Do not upload the input files, `influence_input.rds`, or `influence_results_local.rds`.

Historical GMM profiles and imputed analysis sets are not used in this version. The descriptive profiles use observed joint-biomarker LEARN medians. See `session_info.txt` for the executed environment.

## V4 figures and grouped table

Run the primary script first. With authorized inputs, use `Rscript rebuild_original_figures_v4.R INPUT_DIR ANALYSIS_DIR FIGURE_OUTPUT_DIR`, where ANALYSIS_DIR is the primary script output containing median_profile.rds and Figure2_source_data.csv. This rebuilds main Figures 1–4 and grouped Table 1. Figure 1/2 individual observations are displayed in the figures; no participant-level data file is supplied. Local model RDS files must not be uploaded. The figure script additionally requires patchwork.
