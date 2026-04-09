# -------------------------------------------------------------------------
# NO2 case study: run deployment-oriented validation analyses
#
# Purpose:
#   Prepare the NO2 case-study data for Germany, define TWCV/IWCV settings,
#   run deployment-oriented validation analyses for selected models, and save
#   raw analysis outputs for downstream aggregation and plotting.
#
# Inputs:
#   - inst/extdata/no2_2018.gpkg
#   - inst/extdata/no2_grids.tif
#
# Outputs:
#   - Raw result object written to `no2_results/`
#   - Prepared model-data object written to `no2_results/`
#   - Per-model saved analysis objects written to `no2_analysis/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - This script reflects the main NO2 case-study analysis settings.
#   - Additional exploratory model checks used during development have been
#     removed from the active script body.
# -------------------------------------------------------------------------

devtools::load_all()

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

data_dir <- "inst/extdata"
results_dir <- "no2_results"
analysis_dir <- "no2_analysis"
summary_dir <- "no2_summary"
fig_dir <- "no2_figures"

dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(analysis_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

sample_file <- file.path(data_dir, "no2_2018.gpkg")
grid_file <- file.path(data_dir, "no2_grids.tif")

# -------------------------------------------------------------------------
# Analysis settings
# -------------------------------------------------------------------------

response_col <- "annual_mean"

models_to_run <- c("rf", "ked")

cv_k <- 10
knndm_k <- 10
balance_by <- 0.2
fine_balance_by <- 0.1
shrink_lambda <- 0.2
quantile_by <- 0.2

n_buffered_tasks <- 10000
verbose_level <- 2
overwrite_existing <- TRUE

# -------------------------------------------------------------------------
# Prepare NO2 case-study data
# -------------------------------------------------------------------------

cs <- prepare_no2_case_study(
  sample_file = sample_file,
  grid_file = grid_file,
  response_col = response_col
)

dat_no2 <- prepare_no2_model_data(
  sample_sf = cs$sample_sf,
  grid_sf = cs$grid_sf
)

# -------------------------------------------------------------------------
# Define case specification and TWCV/IWCV settings
# -------------------------------------------------------------------------

case_spec <- make_no2_case_spec()

twcv_specs_no2 <- make_twcv_spec_set_full(
  predictor_vars = case_spec$predictor_vars,
  env_vars = case_spec$env_vars,
  include_distance = TRUE,
  balance_by = balance_by,
  shrink_lambda = shrink_lambda,
  fine_balance_by = fine_balance_by
)

# Exclude extended variants from the main analysis run
# (the set of predictors is not large enough to make that distinction)
twcv_specs_no2$twcv_extended <- NULL
twcv_specs_no2$twcv_extended_fine <- NULL

# Use the main TWCV balancing variables also for IWCV
# (these include distance d)
iwcv_vars_no2 <- twcv_specs_no2$twcv$balancing_vars

# Minimum training size required for valid resampling splits
min_train_n <- round(0.9 * nrow(dat_no2$sample))

# -------------------------------------------------------------------------
# Run NO2 analyses
# -------------------------------------------------------------------------

res_no2 <- analyze_no2_models(
  sample_dat = dat_no2$sample,
  grid_dat = dat_no2$grid,
  models = models_to_run,
  twcv_specs = twcv_specs_no2,
  iwcv_vars = iwcv_vars_no2,
  cv_k = cv_k,
  knndm_k = knndm_k,
  min_train_n = min_train_n,
  n_buffered_tasks = n_buffered_tasks,
  overwrite_existing = overwrite_existing,
  quantile_by = quantile_by,
  verbose = verbose_level
)

# -------------------------------------------------------------------------
# Save outputs
# -------------------------------------------------------------------------

saveRDS(
  res_no2,
  file = file.path(results_dir, "res_no2.rds")
)

saveRDS(
  dat_no2,
  file = file.path(results_dir, "no2_data.rds")
)

save_no2_analysis_result(
  res_no2$results$rf,
  dir = analysis_dir,
  prefix = "no2"
)

save_no2_analysis_result(
  res_no2$results$ked,
  dir = analysis_dir,
  prefix = "no2"
)

# -------------------------------------------------------------------------
# End
# -------------------------------------------------------------------------

cat("NO2 analysis completed.\n")
