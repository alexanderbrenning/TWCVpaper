# -------------------------------------------------------------------------
# NO2 case study: diagnostics and exploratory inspection
#
# Purpose:
#   Inspect saved NO2 analysis results after the main deployment-oriented
#   validation run. This script is intended for exploratory diagnostics,
#   model checks, and comparison of fitted models and uncertainty estimates.
#
# Inputs:
#   - no2_results/res_no2.rds
#   - no2_results/no2_data.rds
#
# Outputs:
#   - No required outputs; prints summaries to the console
#
# Notes:
#   - Run this script after the main NO2 analysis script.
#   - This is not part of the core reproducible analysis pipeline; it is a
#     diagnostics helper for model checking and debugging.
# -------------------------------------------------------------------------

devtools::load_all()

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "no2_results"

# -------------------------------------------------------------------------
# Load saved results
# -------------------------------------------------------------------------

res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))
dat_no2 <- readRDS(file.path(results_dir, "no2_data.rds"))

# -------------------------------------------------------------------------
# Basic structure checks
# -------------------------------------------------------------------------

str(res_no2, max.level = 2)

cat("\nAvailable model results:\n")
print(names(res_no2$results))

# -------------------------------------------------------------------------
# Deployment-level model-based risk proxies
# -------------------------------------------------------------------------

cat("\nModel-based deployment-risk proxies:\n")
print(res_no2$results$rf$grid_prediction$model_based)
print(res_no2$results$ked$grid_prediction$model_based)

# If later re-activated:
# print(res_no2$results$ked_het_pop$grid_prediction$model_based)

# -------------------------------------------------------------------------
# Distance-discrepancy diagnostics
# -------------------------------------------------------------------------

cat("\nDistance discrepancy table (ked):\n")
print(res_no2$results$ked$distance_discrepancy_table)

# -------------------------------------------------------------------------
# Available estimator names
# -------------------------------------------------------------------------

cat("\nCV estimator names (ked):\n")
print(names(res_no2$results$ked$cv_random$estimators))
print(names(res_no2$results$ked$cv_spatial$estimators))
print(names(res_no2$results$ked$buffered_loo$results$estimators))
print(names(res_no2$results$ked$cv_knndm_geo$estimators))

# If later re-activated:
# print(names(res_no2$results$ked_het_pop$cv_random$estimators))
# print(names(res_no2$results$ked_het_pop$cv_spatial$estimators))
# print(names(res_no2$results$ked_het_pop$buffered_loo$results$estimators))

# -------------------------------------------------------------------------
# Loss-table previews
# -------------------------------------------------------------------------

cat("\nHead of random CV losses (ked):\n")
print(head(res_no2$results$ked$cv_random$losses))

cat("\nHead of buffered LOO losses (ked):\n")
print(head(res_no2$results$ked$buffered_loo$results$losses))

# If later re-activated:
# print(head(res_no2$results$ked_het_pop$cv_random$losses))
# print(head(res_no2$results$ked_het_pop$buffered_loo$results$losses))

# -------------------------------------------------------------------------
# Variogram-fit diagnostics
# -------------------------------------------------------------------------

cat("\nVariogram fit status (ked):\n")
print(res_no2$results$ked$fit$variogram_fit_status)

cat("\nVariogram start model (ked):\n")
print(res_no2$results$ked$fit$variogram_fit_start_model)

# If later re-activated:
# print(res_no2$results$ked_het_pop$fit$variogram_fit_status)
# print(res_no2$results$ked_het_pop$fit$variogram_fit_start_model)

# -------------------------------------------------------------------------
# Compare prediction-variance fields
# -------------------------------------------------------------------------

cat("\nSummary of prediction variance (ked):\n")
print(summary(res_no2$results$ked$grid_prediction$prediction_variance))

# If later re-activated:
# cat("\nSummary of prediction variance (ked_het_pop):\n")
# print(summary(res_no2$results$ked_het_pop$grid_prediction$prediction_variance))

# -------------------------------------------------------------------------
# Compare CV estimators with model-based proxy
# -------------------------------------------------------------------------

cat("\nModel-based estimate vs CV estimators (ked):\n")
print(res_no2$results$ked$model_based)
print(res_no2$results$ked$cv_random$estimators)
print(res_no2$results$ked$cv_spatial$estimators)
print(res_no2$results$ked$buffered_loo$results$estimators)
print(res_no2$results$ked$cv_knndm_geo$estimators)

# -------------------------------------------------------------------------
# Optional heteroskedastic diagnostics
# -------------------------------------------------------------------------

# If later re-activated:
# cat("\nSummary of sigma2_hat (ked_het_pop):\n")
# print(summary(res_no2$results$ked_het_pop$fit$train_data$sigma2_hat))
#
# cat("\nStandard deviation of sigma2_hat (ked_het_pop):\n")
# print(sd(res_no2$results$ked_het_pop$fit$train_data$sigma2_hat))
#
# cat("\nCorrelation between population density and sigma2_hat (ked_het_pop):\n")
# print(cor(
#   res_no2$results$ked_het_pop$fit$train_data$pop_dens_local,
#   res_no2$results$ked_het_pop$fit$train_data$sigma2_hat
# ))

cat("\nNO2 diagnostics completed.\n")
