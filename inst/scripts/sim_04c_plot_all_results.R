# -------------------------------------------------------------------------
# Simulation study: summarize results across all scenarios
#
# Purpose:
#   Read aggregated simulation-study results, summarize estimator performance
#   across all simulation scenarios, and generate manuscript figures showing
#   mean bias and variability of RMSE estimators.
#
# Inputs:
#   - Aggregated result object in `sim_aggregated/analysis_aggregated.rds`
#
# Outputs:
#   - Figure files written to `sim_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file names are kept fixed because they are already used in the
#     manuscript.
#   - Estimator selection, ordering, and labels are controlled through the
#     single `estimator_spec` table below.
# -------------------------------------------------------------------------

devtools::load_all()

library(ggplot2)
library(dplyr)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

agg_file <- file.path("sim_aggregated", "analysis_aggregated.rds")
fig_dir <- "sim_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Load aggregated data
# -------------------------------------------------------------------------

agg <- readRDS(agg_file)
est <- agg$estimators

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

# Estimator specification:
# - estimator: internal identifier in aggregated results
# - label: display label in figures
# - order: plotting order
# - keep: whether to include this estimator in the current paper figures
#
# The full comparison retains the original supplementary estimator set.
# Additional buffered specifications are shown in dedicated sensitivity plots.
estimator_spec <- data.frame(
  estimator = c(
    "model_based",
    "loocv",
    "random_unweighted",
    "random_iwcv",
    "random_twcv",
    "random_twcv_extended",
    "spatial_unweighted",
    "spatial_twcv",
    "spatial_twcv_extended",
    "knndm_geo_unweighted",
    "knndm_geo_dwcv",
    "knndm_geo_twcv",
    "knndm_geo_twcv_extended",
    "knndm_feature_unweighted",
    "knndm_feature_dwcv",
    "knndm_feature_twcv",
    "knndm_feature_extended_unweighted",
    "knndm_feature_extended_dwcv",
    "knndm_feature_extended_twcv_extended",
    "buffered_iwcv",
    "buffered_dwcv",
    "buffered_twcv",
    "buffered_twcv_fine",
    "buffered_twcv_extended",
    "buffered_twcv_extended_fine"
  ),
  label = c(
    "Model-based",
    "LOOCV",
    "Unweighted random CV",
    "IW random CV",
    "TW random CV",
    "TW random CV (extended)",
    "Unweighted LOBOCV",
    "TW LOBOCV",
    "TW LOBOCV (extended)",
    "Unweighted spatial kNNDM CV",
    "DW spatial kNNDM CV",
    "TW spatial kNNDM CV",
    "TW spatial kNNDM CV (extended)",
    "Unweighted feature kNNDM CV",
    "DW feature kNNDM CV",
    "TW feature kNNDM CV",
    "Unweighted feature kNNDM CV (extended)",
    "DW feature kNNDM CV (extended)",
    "TW feature kNNDM CV (extended)",
    "IW target-buffered LOO CV",
    "DW target-buffered LOO CV",
    "TW target-buffered LOO CV",
    "TW target-buffered LOO CV (fine)",
    "TW target-buffered LOO CV (extended)",
    "TW target-buffered LOO CV (extended, fine)"
  ),
  stringsAsFactors = FALSE
)

# Principal comparisons only; factor levels run bottom to top after coord_flip().
principal_ids <- c(
  "buffered_twcv",
  "random_twcv",
  "buffered_iwcv",
  "random_iwcv",
  "knndm_feature_unweighted",
  "buffered_dwcv",
  "knndm_geo_unweighted",
  "spatial_unweighted",
  "random_unweighted"
)
# Keep other variants in the full supplementary plots, below the principal group.
# TW, IW and DW denote target, importance and distance weighting.
# IWCV still uses the extended descriptor set as described in the Methods.
estimator_spec$order <- match(
  estimator_spec$estimator,
  c(setdiff(estimator_spec$estimator, principal_ids), rev(principal_ids))
)
# Preserve the original full comparison (including LOOCV and model-based
# estimates) in sfig2 and sfig3. Other weighted combinations remain in
# sim_04d_plot_weights.R; buffered sensitivity variants are plotted below.
comparison_ids <- append(principal_ids, "knndm_geo_twcv", after = 2L)
comparison_ids <- c(comparison_ids, "loocv", "model_based")
# Explicit top-to-bottom order for the full supplementary comparison.
estimator_spec$order <- match(estimator_spec$estimator,
  c(setdiff(estimator_spec$estimator, comparison_ids), rev(comparison_ids)))
sensitivity_ids <- c("buffered_dwcv", "buffered_twcv", "buffered_twcv_fine",
                     "buffered_twcv_extended", "buffered_twcv_extended_fine")
estimator_spec$keep <- estimator_spec$estimator %in% c(comparison_ids, sensitivity_ids)

# Optional filters; set to NULL to keep all
filter_model <- NULL
filter_sampling_design <- NULL
filter_trend_scenario <- NULL
filter_eps_range <- NULL
filter_heteroskedastic <- NULL

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

subset_results <- function(x,
                           estimators = NULL,
                           model = NULL,
                           sampling_design = NULL,
                           trend_scenario = NULL,
                           eps_range = NULL,
                           heteroskedastic_eps = NULL) {
  out <- x

  if (!is.null(estimators)) {
    out <- out[out$estimator %in% estimators, , drop = FALSE]
  }
  if (!is.null(model)) {
    out <- out[out$model %in% model, , drop = FALSE]
  }
  if (!is.null(sampling_design)) {
    out <- out[out$sampling_design %in% sampling_design, , drop = FALSE]
  }
  if (!is.null(trend_scenario)) {
    out <- out[out$trend_scenario %in% trend_scenario, , drop = FALSE]
  }
  if (!is.null(eps_range)) {
    out <- out[out$eps_range %in% eps_range, , drop = FALSE]
  }
  if (!is.null(heteroskedastic_eps)) {
    out <- out[out$heteroskedastic_eps %in% heteroskedastic_eps, , drop = FALSE]
  }

  out
}

summarize_rmse_error <- function(
    x,
    group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")) {
  split_idx <- interaction(x[, group_vars], drop = TRUE, lex.order = TRUE)
  pieces <- split(x, split_idx)

  out <- lapply(pieces, function(d) {
    first <- d[1, group_vars, drop = FALSE]
    # Count only finite replicate errors in the Monte Carlo interval.
    d$rmse_error[!is.finite(d$rmse_error)] <- NA_real_

    data.frame(
      first,
      n = sum(is.finite(d$rmse_error)),
      mean_rmse_error = mean(d$rmse_error, na.rm = TRUE),
      median_rmse_error = stats::median(d$rmse_error, na.rm = TRUE),
      sd_rmse_error = stats::sd(d$rmse_error, na.rm = TRUE),
      mad_rmse_error = stats::median(abs(d$rmse_error), na.rm = TRUE),
      mean_abs_rmse_error = mean(abs(d$rmse_error), na.rm = TRUE),
      rmse_of_rmse_error = sqrt(mean(d$rmse_error^2, na.rm = TRUE)),
      mean_w1_over_mean_grid = mean(d$w1_over_mean_grid, na.rm = TRUE),
      mean_mean_ratio = mean(d$mean_ratio_grid_over_est, na.rm = TRUE),
      mean_frac_grid_above_max_est = mean(d$frac_grid_above_max_est, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}

apply_estimator_spec <- function(dat, estimator_spec) {
  keep_spec <- estimator_spec[estimator_spec$keep, , drop = FALSE]

  dat <- dat %>%
    dplyr::filter(estimator %in% keep_spec$estimator) %>%
    dplyr::left_join(keep_spec, by = "estimator")

  if (nrow(dat) == 0) {
    stop("No rows left after applying estimator specification.", call. = FALSE)
  }

  dat$estimator <- factor(
    dat$estimator,
    levels = keep_spec$estimator[order(keep_spec$order)]
  )

  dat$estimator_lab <- factor(
    dat$label,
    levels = keep_spec$label[order(keep_spec$order)]
  )

  dat
}

# -------------------------------------------------------------------------
# Prepare analysis table
# -------------------------------------------------------------------------

dat_main <- subset_results(
  est,
  estimators = estimator_spec$estimator[estimator_spec$keep],
  model = filter_model,
  sampling_design = filter_sampling_design,
  trend_scenario = filter_trend_scenario,
  eps_range = filter_eps_range,
  heteroskedastic_eps = filter_heteroskedastic
)

if (nrow(dat_main) == 0) {
  stop("No rows left after filtering.", call. = FALSE)
}

tw_knndm_valid <- dat_main$estimator == "knndm_geo_twcv" & is.finite(dat_main$rmse_error)
message("TW spatial kNNDM CV: ", sum(tw_knndm_valid), " finite replicate-level estimates found.")
if (!any(tw_knndm_valid)) {
  warning("No finite TW spatial kNNDM CV estimates in saved results; omitting estimator.", call. = FALSE)
  dat_main <- dat_main[dat_main$estimator != "knndm_geo_twcv", , drop = FALSE]
}
dat_main <- apply_estimator_spec(dat_main, estimator_spec)

dat_main$model <- factor(
  dat_main$model,
  levels = c("rf", "ked"),
  labels = c("RF", "HRK")
)

dat_main$sampling_design <- factor(
  dat_main$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

dat_main$scenario <- factor(
  paste0(
    ifelse(dat_main$trend_scenario == "weak", "Weak trend", "Strong trend"),
    "\n\u03c1 = ", dat_main$eps_range
  )
)

# -------------------------------------------------------------------------
# Summary tables
# -------------------------------------------------------------------------

summary_dat <- dplyr::filter(dat_main, estimator %in% comparison_ids)

summary_tbl <- summarize_rmse_error(
  summary_dat,
  group_vars = c("model", "sampling_design", "scenario", "estimator")
)

summary_estimator <- summarize_rmse_error(
  summary_dat,
  group_vars = c("model", "estimator")
)

saveRDS(summary_tbl, file.path("sim_aggregated", "rmse_error_summary_all_scenarios.rds"))
saveRDS(summary_estimator, file.path("sim_aggregated", "rmse_error_summary_by_estimator_all_scenarios.rds"))

# -------------------------------------------------------------------------
# Figure A: mean RMSE estimator error across scenarios
# -------------------------------------------------------------------------

mean_tbl <- summarize_rmse_error(
  dat_main,
  group_vars = c("model", "sampling_design", "scenario", "estimator")
)

mean_tbl <- apply_estimator_spec(mean_tbl, estimator_spec)

comparison_tbl <- dplyr::filter(mean_tbl, estimator %in% comparison_ids)

pA <- ggplot(comparison_tbl, aes(x = estimator_lab, y = mean_rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point() +
  geom_errorbar(
    aes(
      ymin = mean_rmse_error - 1.96 * sd_rmse_error / sqrt(n),
      ymax = mean_rmse_error + 1.96 * sd_rmse_error / sqrt(n)
    ),
    width = 0
  ) +
  coord_flip() +
  facet_grid(model + scenario ~ sampling_design) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error",
    title = NULL
  )

print(pA)
save_plot(pA, "sfig2.png", width = 9, height = 12, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Figure B: SD of RMSE estimator error across scenarios
# -------------------------------------------------------------------------

sd_tbl <- comparison_tbl

pSD <- ggplot(sd_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_point() +
  coord_flip() +
  facet_grid(model + scenario ~ sampling_design) +
  theme_bw() +
  labs(
    x = NULL,
    y = "SD of RMSE estimator error",
    title = NULL
  )

print(pSD)
save_plot(pSD, "sfig3.png", width = 9, height = 12, fig_dir = fig_dir)

# Dedicated sensitivity plots: same buffered LOO design, different calibration specifications.
sensitivity_tbl <- mean_tbl %>%
  dplyr::filter(estimator %in% sensitivity_ids)
# Show the distance-only reference, then successively richer TWCV variants.
sensitivity_tbl$estimator_lab <- factor(
  sensitivity_tbl$label,
  levels = estimator_spec$label[match(rev(sensitivity_ids), estimator_spec$estimator)]
)
if (nrow(sensitivity_tbl) > 0) {
  p_sensitivity_bias <- pA %+% sensitivity_tbl
  p_sensitivity_sd <- pSD %+% sensitivity_tbl
  save_plot(p_sensitivity_bias, "sfig_sensitivity_bias.png", width = 9, height = 9, fig_dir = fig_dir)
  save_plot(p_sensitivity_sd, "sfig_sensitivity_sd.png", width = 9, height = 9, fig_dir = fig_dir)
}

# Combined bias--variability criterion on the same estimator/scenario grid.
p_rmsee <- ggplot(comparison_tbl, aes(x = estimator_lab, y = rmse_of_rmse_error)) +
  geom_point(na.rm = TRUE) + coord_flip() +
  facet_grid(model + scenario ~ sampling_design) + theme_bw() +
  labs(x = NULL, y = "Root mean squared RMSE estimation error")
save_plot(p_rmsee, "sfig_rmsee.png", width = 9, height = 12, fig_dir = fig_dir)

# Compact sensitivity figure: equal averages of setting-specific bias and SD.
# No pooled SD or Monte Carlo interval is implied by these averages.
compact <- sensitivity_tbl |>
  group_by(model, sampling_design, estimator_lab) |>
  summarise(bias = mean(mean_rmse_error), variability = mean(sd_rmse_error),
            n_settings = n(), .groups = "drop")
stopifnot(nrow(compact) > 0, all(compact$n_settings == 4L),
          all(is.finite(compact$bias)), all(is.finite(compact$variability)))
compact_plot <- function(metric, axis) {
  p <- ggplot(compact, aes(x = estimator_lab, y = .data[[metric]])) +
    geom_point() + coord_flip() + facet_grid(model ~ sampling_design) +
    theme_bw(base_size = 10) + labs(x = NULL, y = axis)
  if (metric == "bias") p <- p + geom_hline(yintercept = 0, linetype = 2)
  p
}
compact_bias <- compact_plot("bias", "Mean setting-specific bias")
compact_sd <- compact_plot("variability", "Mean setting-specific SD")
save_plot(patchwork::wrap_plots(compact_bias, compact_sd, ncol = 1),
          "sfig_sensitivity_compact.png", width = 10, height = 7, fig_dir = fig_dir)
