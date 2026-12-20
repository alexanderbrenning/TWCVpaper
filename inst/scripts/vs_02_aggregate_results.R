# -------------------------------------------------------------------------
# Virtual-species simulation study: aggregate raw results
#
# Purpose:
#   Read raw virtual-species simulation outputs, flatten estimator results
#   and weight diagnostics, compute summary tables, and save aggregated
#   outputs for downstream analysis and plotting.
#
# Inputs:
#   - Raw iteration-level result files in `vs_results/`
#
# Outputs:
#   - Flattened result tables in `vs_summary/`
#   - Aggregated summary tables in `vs_summary/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - This script assumes that raw simulation outputs were created by
#     `vs_01_simulate_and_analyze.R`.
#   - Existing summary files are overwritten.
# -------------------------------------------------------------------------

devtools::load_all()

library(dplyr)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "vs_results"
summary_dir <- "vs_summary"

if (!dir.exists(summary_dir)) {
  dir.create(summary_dir, recursive = TRUE)
}

# -------------------------------------------------------------------------
# Small script-specific helpers
# -------------------------------------------------------------------------

extract_named_scalar <- function(x, nm) {
  if (is.null(x)) return(NA_real_)
  if (length(x) == 0) return(NA_real_)
  if (!is.null(names(x)) && nm %in% names(x)) return(unname(x[[nm]]))
  NA_real_
}

make_plot_estimator_name <- function(scheme, estimator) {
  est_clean <- sub("^twcv_extended$", "twcv", estimator)

  if (scheme == "loocv" && estimator == "unweighted") {
    return("loocv")
  }
  if (scheme == "cv_random") {
    return(paste0("random_", est_clean))
  }
  if (scheme == "cv_spatial") {
    return(paste0("spatial_", est_clean))
  }
  if (scheme == "buffered_loo") {
    return(paste0("buffered_", est_clean))
  }
  if (scheme == "cv_knndm_geo") {
    return(paste0("knndm_geo_", est_clean))
  }
  if (scheme == "cv_knndm_feature") {
    return(paste0("knndm_feature_", est_clean))
  }

  paste0(scheme, "_", est_clean)
}

# -------------------------------------------------------------------------
# Read raw result files
# -------------------------------------------------------------------------

# Read only the fields needed by the aggregation; do not retain all task grids.
read_vs_summary_only <- function(f) {
  obj <- readRDS(f)
  # The figures need estimator summaries, weights and case IDs only.
  obj$diagnostics <- NULL
  for (design in names(obj$results)) {
    for (model in names(obj$results[[design]])) {
      rr <- obj$results[[design]][[model]]
      rr$tasks <- NULL
      for (nm in c("loocv", "cv_random", "cv_spatial", "cv_knndm_geo",
                   "cv_knndm_feature", "buffered_loo")) {
        if (!is.null(rr[[nm]])) {
          rr[[nm]]$losses <- NULL
          rr[[nm]]$folds <- NULL
          rr[[nm]]$task_object <- NULL
        }
      }
      obj$results[[design]][[model]] <- rr
    }
  }
  obj
}

read_virtual_species_results <- function(
    results_dir = "vs_results",
    pattern = "^vsim_iter_.*\\.rds$") {
  
  files <- sort(list.files(
    results_dir,
    pattern = pattern,
    full.names = TRUE
  ))
  
  if (length(files) == 0L) {
    stop("No result files found in: ", results_dir, call. = FALSE)
  }
  
  objs <- lapply(files, function(f) {
    tryCatch(
      read_vs_summary_only(f),
      error = function(e) {
        stop(
          "Cannot read result file: ", f,
          "\nFile size: ", file.info(f)$size, " bytes",
          "\nOriginal error: ", conditionMessage(e),
          call. = FALSE
        )
      }
    )
  })
  
  names(objs) <- basename(files)
  
  message("Successfully loaded ", length(objs), " result files.")
  
  objs
}

# -------------------------------------------------------------------------
# Flatten estimator results
# -------------------------------------------------------------------------

# Start from the package-level flattened result table and augment it with
# deployment bias / MAE information plus plotting-oriented estimator labels.
flatten_virtual_species_results_extended <- function(res_list) {
  base_flat <- flatten_virtual_species_results(res_list)

  extra_rows <- list()
  kk <- 0L

  for (obj in res_list) {
    iter_id <- obj$iter_id %||% NA_integer_

    for (design in names(obj$results)) {
      for (model in names(obj$results[[design]])) {
        rr <- obj$results[[design]][[model]]

        dep_perf <- rr$deployment$performance %||% NULL
        dep_bias <- extract_named_scalar(dep_perf, "bias")
        dep_mse  <- rr$deployment$deployment_risk %||% extract_named_scalar(dep_perf, "mse")
        dep_rmse <- sqrt(dep_mse)
        dep_mae  <- extract_named_scalar(dep_perf, "mae")

        # Optional model-based deployment-risk estimate
        mb_obj <- rr$deployment$model_based %||% NULL
        mb_mse <- if (is.null(mb_obj)) {
          NA_real_
        } else if (is.atomic(mb_obj) && length(mb_obj) == 1) {
          as.numeric(mb_obj)
        } else if (!is.null(names(mb_obj)) && "mse" %in% names(mb_obj)) {
          as.numeric(mb_obj[["mse"]])
        } else if (!is.null(names(mb_obj)) && "rmse" %in% names(mb_obj)) {
          as.numeric(mb_obj[["rmse"]])^2
        } else {
          NA_real_
        }

        kk <- kk + 1L
        extra_rows[[kk]] <- data.frame(
          iter_id = iter_id,
          design = design,
          model = model,
          scheme = "deployment",
          estimator = "model_based",
          estimator_raw = "model_based",
          deployment_bias = dep_bias,
          deployment_mse = dep_mse,
          deployment_rmse = dep_rmse,
          deployment_mae = dep_mae,
          estimate_bias = NA_real_,
          estimate_mse = mb_mse,
          estimate_rmse = if (is.finite(mb_mse)) sqrt(mb_mse) else NA_real_,
          estimate_mae = NA_real_,
          stringsAsFactors = FALSE
        )

        scheme_names <- c("loocv", "cv_random", "cv_spatial", "cv_knndm_geo", "cv_knndm_feature")

        for (scheme in scheme_names) {
          if (is.null(rr[[scheme]]) || is.null(rr[[scheme]]$estimators)) next

          ests <- rr[[scheme]]$estimators
          for (est_name in names(ests)) {
            est <- ests[[est_name]]
            plot_est_name <- make_plot_estimator_name(scheme, est_name)

            kk <- kk + 1L
            extra_rows[[kk]] <- data.frame(
              iter_id = iter_id,
              design = design,
              model = model,
              scheme = scheme,
              estimator = plot_est_name,
              estimator_raw = est_name,
              deployment_bias = dep_bias,
              deployment_mse = dep_mse,
              deployment_rmse = dep_rmse,
              deployment_mae = dep_mae,
              estimate_bias = extract_named_scalar(est, "bias"),
              estimate_mse = extract_named_scalar(est, "mse"),
              estimate_rmse = sqrt(extract_named_scalar(est, "mse")),
              estimate_mae = extract_named_scalar(est, "mae"),
              stringsAsFactors = FALSE
            )
          }
        }

        if (!is.null(rr$buffered_loo) && !is.null(rr$buffered_loo$estimators)) {
          ests <- rr$buffered_loo$estimators

          for (est_name in names(ests)) {
            est <- ests[[est_name]]
            plot_est_name <- make_plot_estimator_name("buffered_loo", est_name)

            kk <- kk + 1L
            extra_rows[[kk]] <- data.frame(
              iter_id = iter_id,
              design = design,
              model = model,
              scheme = "buffered_loo",
              estimator = plot_est_name,
              estimator_raw = est_name,
              deployment_bias = dep_bias,
              deployment_mse = dep_mse,
              deployment_rmse = dep_rmse,
              deployment_mae = dep_mae,
              estimate_bias = extract_named_scalar(est, "bias"),
              estimate_mse = extract_named_scalar(est, "mse"),
              estimate_rmse = sqrt(extract_named_scalar(est, "mse")),
              estimate_mae = extract_named_scalar(est, "mae"),
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  extra_flat <- dplyr::bind_rows(extra_rows)

  # Keep the richer script-specific version if available
  results_flat <- extra_flat %>%
    mutate(
      bias_mse = estimate_mse - deployment_mse,
      bias_rmse = estimate_rmse - deployment_rmse,
      bias_mae = estimate_mae - deployment_mae,
      sqerr_mse = bias_mse^2,
      sqerr_rmse = bias_rmse^2,
      sqerr_mae = bias_mae^2
    )

  results_flat
}

# -------------------------------------------------------------------------
# Flatten weight diagnostics
# -------------------------------------------------------------------------

flatten_weight_diagnostics <- function(res_list) {
  rows <- list()
  kk <- 0L

  for (obj in res_list) {
    iter_id <- obj$iter_id %||% NA_integer_

    for (design in names(obj$results)) {
      for (model in names(obj$results[[design]])) {
        rr <- obj$results[[design]][[model]]

        scheme_map <- list(
          cv_random = rr$cv_random,
          cv_spatial = rr$cv_spatial,
          cv_knndm_geo = rr$cv_knndm_geo,
          cv_knndm_feature = rr$cv_knndm_feature,
          buffered_loo = rr$buffered_loo
        )

        for (scheme in names(scheme_map)) {
          ss <- scheme_map[[scheme]]
          if (is.null(ss) || is.null(ss$weights)) next

          for (wname in names(ss$weights)) {
            ww <- ss$weights[[wname]]
            if (is.null(ww)) next

            wvec <- ww$weights %||% NULL
            unit_id <- ww$unit_id
            n_original <- obj$settings$n
            case_w <- if (!is.null(wvec) && length(unit_id) == length(wvec) && !anyNA(unit_id)) {
              as.numeric(rowsum(matrix(wvec, ncol = 1L), unit_id, reorder = FALSE))
            } else {
              NULL
            }
            n_cases <- if (!is.null(case_w)) length(case_w) else NA_integer_
            ess <- if (!is.null(case_w)) effective_sample_size(case_w) else NA_real_

            kk <- kk + 1L
            rows[[kk]] <- data.frame(
              iter_id = iter_id,
              design = design,
              model = model,
              scheme = scheme,
              weight_type = wname,
              converged = ww$converged %||% NA,
              iterations = ww$iterations %||% NA_integer_,
              shrink_lambda = ww$shrink_lambda %||% NA_real_,
              n_cases = n_cases,
              n_original = n_original,
              ess = ess,
              ess_fraction = if (is.finite(ess) && length(n_original) == 1L && is.finite(n_original) && n_original > 0) ess / n_original else NA_real_,
              max_weight = if (!is.null(wvec)) max(wvec, na.rm = TRUE) else NA_real_,
              gini = if (!is.null(wvec)) gini_coefficient(wvec) else NA_real_,
              balancing_vars = paste(ww$balancing_vars %||% character(0), collapse = ","),
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  dplyr::bind_rows(rows)
}

# -------------------------------------------------------------------------
# Summaries
# -------------------------------------------------------------------------

summarize_virtual_species_results <- function(results_flat) {
  results_flat %>%
    group_by(design, model, scheme, estimator) %>%
    summarise(
      n = n(),

      mean_deployment_rmse = mean(deployment_rmse, na.rm = TRUE),
      mean_estimate_rmse = mean(estimate_rmse, na.rm = TRUE),

      sd_rmse_error = stats::sd(bias_rmse, na.rm = TRUE),
      bias_rmse = mean(bias_rmse, na.rm = TRUE),
      rmse_of_rmse_estimator = sqrt(mean(sqerr_rmse, na.rm = TRUE)),

      sd_mse_error = stats::sd(bias_mse, na.rm = TRUE),
      bias_mse = mean(bias_mse, na.rm = TRUE),
      rmse_of_mse_estimator = sqrt(mean(sqerr_mse, na.rm = TRUE)),

      bias_mae = mean(bias_mae, na.rm = TRUE),
      sd_mae_error = stats::sd(bias_mae, na.rm = TRUE),
      rmse_of_mae_estimator = sqrt(mean(sqerr_mae, na.rm = TRUE)),

      .groups = "drop"
    )
}

summarize_weight_diagnostics_vs <- function(weights_flat) {
  safe_mean <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    mean(x)
  }

  safe_median <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    stats::median(x)
  }

  safe_max <- function(x) {
    x <- x[is.finite(x)]
    if (length(x) == 0) return(NA_real_)
    max(x)
  }

  weights_flat %>%
    dplyr::group_by(design, model, scheme, weight_type) %>%
    dplyr::summarise(
      n = dplyr::n(),
      frac_converged = mean(converged %in% TRUE, na.rm = TRUE),
      mean_iterations = safe_mean(iterations),
      median_iterations = safe_median(iterations),
      max_iterations = safe_max(iterations),
      mean_ess = safe_mean(ess),
      median_ess = safe_median(ess),
      mean_ess_fraction = safe_mean(ess_fraction),
      median_ess_fraction = safe_median(ess_fraction),
      mean_max_weight = safe_mean(max_weight),
      mean_gini = safe_mean(gini),
      .groups = "drop"
    )
}


# Use the package-level summarize_weight_diagnostics() rather than redefining it.

# -------------------------------------------------------------------------
# Run aggregation
# -------------------------------------------------------------------------

res_list <- read_virtual_species_results(results_dir = results_dir)

results_flat <- flatten_virtual_species_results_extended(res_list)
weights_flat <- flatten_weight_diagnostics(res_list)

results_summary <- summarize_virtual_species_results(results_flat)
weights_summary <- summarize_weight_diagnostics_vs(weights_flat)

saveRDS(results_flat, file.path(summary_dir, "results_flat.rds"))
saveRDS(weights_flat, file.path(summary_dir, "weights_flat.rds"))
saveRDS(results_summary, file.path(summary_dir, "results_summary.rds"))
saveRDS(weights_summary, file.path(summary_dir, "weights_summary.rds"))

print(results_summary)
print(weights_summary)
