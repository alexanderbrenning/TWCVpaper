# -------------------------------------------------------------------------
# NO2 case study: aggregate analysis results
#
# Purpose:
#   Read saved NO2 case-study analysis outputs, extract estimator results
#   across validation designs and models, and save tidy wide/long result
#   tables for downstream plotting and reporting.
#
# Inputs:
#   - no2_results/res_no2.rds
#
# Outputs:
#   - no2_summary/no2_results_flat.rds
#   - no2_summary/no2_results_long.rds
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Unlike the simulation study, this is a single case study,
#     so no across-iteration summaries are computed here.
# -------------------------------------------------------------------------

devtools::load_all()

library(dplyr)
library(tidyr)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "no2_results"
summary_dir <- "no2_summary"

dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Load saved results
# -------------------------------------------------------------------------

res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

extract_named_scalar <- function(x, nm) {
  if (is.null(x)) return(NA_real_)
  if (length(x) == 0) return(NA_real_)
  if (!is.null(names(x)) && nm %in% names(x)) return(unname(x[[nm]]))
  NA_real_
}

extract_estimator_block <- function(est_list, design_name, model_name) {
  if (is.null(est_list)) return(NULL)

  dplyr::bind_rows(lapply(names(est_list), function(est_name) {
    est <- est_list[[est_name]]
    if (is.null(est)) return(NULL)

    tibble::tibble(
      model = model_name,
      design = design_name,
      estimator = est_name,
      rmse = extract_named_scalar(est, "rmse"),
      mse  = extract_named_scalar(est, "mse"),
      mae  = extract_named_scalar(est, "mae"),
      bias = extract_named_scalar(est, "bias")
    )
  }))
}

extract_model_results <- function(res_model, model_name) {
  rows <- list()

  # Model-based proxy
  if (!is.null(res_model$grid_prediction$model_based)) {
    mb <- res_model$grid_prediction$model_based
    rows[[length(rows) + 1L]] <- tibble::tibble(
      model = model_name,
      design = "model_based",
      estimator = "model_based",
      rmse = extract_named_scalar(mb, "rmse"),
      mse  = extract_named_scalar(mb, "mse"),
      mae  = extract_named_scalar(mb, "mae"),
      bias = extract_named_scalar(mb, "bias")
    )
  }

  # LOOCV
  if (!is.null(res_model$loocv) &&
      !is.null(res_model$loocv$estimators) &&
      !is.null(res_model$loocv$estimators$unweighted)) {
    est <- res_model$loocv$estimators$unweighted
    rows[[length(rows) + 1L]] <- tibble::tibble(
      model = model_name,
      design = "loocv",
      estimator = "unweighted",
      rmse = extract_named_scalar(est, "rmse"),
      mse  = extract_named_scalar(est, "mse"),
      mae  = extract_named_scalar(est, "mae"),
      bias = extract_named_scalar(est, "bias")
    )
  }

  # Resampling-based designs
  rows[[length(rows) + 1L]] <- extract_estimator_block(
    res_model$cv_random$estimators,
    "cv_random",
    model_name
  )

  rows[[length(rows) + 1L]] <- extract_estimator_block(
    res_model$cv_spatial$estimators,
    "cv_spatial",
    model_name
  )

  # Buffered LOO still uses the nested structure in the NO2 workflow
  if (!is.null(res_model$buffered_loo) &&
      !is.null(res_model$buffered_loo$results) &&
      !is.null(res_model$buffered_loo$results$estimators)) {
    rows[[length(rows) + 1L]] <- extract_estimator_block(
      res_model$buffered_loo$results$estimators,
      "buffered_loo",
      model_name
    )
  }

  if (!is.null(res_model$cv_knndm_geo)) {
    rows[[length(rows) + 1L]] <- extract_estimator_block(
      res_model$cv_knndm_geo$estimators,
      "cv_knndm_geo",
      model_name
    )
  }

  if (!is.null(res_model$cv_knndm_feature)) {
    rows[[length(rows) + 1L]] <- extract_estimator_block(
      res_model$cv_knndm_feature$estimators,
      "cv_knndm_feature",
      model_name
    )
  }

  dplyr::bind_rows(rows)
}

aggregate_no2_results <- function(res_no2) {
  models <- names(res_no2$results)

  tbl_flat <- dplyr::bind_rows(
    lapply(models, function(m) {
      extract_model_results(res_no2$results[[m]], m)
    })
  )

  tbl_long <- tbl_flat %>%
    tidyr::pivot_longer(
      cols = c(rmse, mse, mae, bias),
      names_to = "metric",
      values_to = "value"
    )

  list(
    flat = tbl_flat,
    long = tbl_long
  )
}

# -------------------------------------------------------------------------
# Run aggregation
# -------------------------------------------------------------------------

agg <- aggregate_no2_results(res_no2)

# Save R objects
saveRDS(agg$flat, file.path(summary_dir, "no2_results_flat.rds"))
saveRDS(agg$long, file.path(summary_dir, "no2_results_long.rds"))

cat("NO2 aggregation completed.\n")
