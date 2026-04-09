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
# The active keep-selection matches the figures used in the paper.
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
    "Random CV",
    "Random IWCV (extended)",
    "Random TWCV",
    "Random TWCV (extended)",
    "LOBOCV",
    "LOBO TWCV",
    "LOBO TWCV (extended)",
    "Spatial kNNDM",
    "Spatial kNNDM + DWCV",
    "Spatial kNNDM + TWCV",
    "Spatial kNNDM + TWCV (extended)",
    "Feature kNNDM",
    "Feature kNNDM + DWCV",
    "Feature kNNDM + TWCV",
    "Feature kNNDM (extended)",
    "Feature kNNDM (extended) + DWCV",
    "Feature kNNDM (extended) + TWCV (extended)",
    "Buffered IWCV (extended)",
    "Buffered DWCV",
    "Buffered TWCV",
    "Buffered TWCV (fine)",
    "Buffered TWCV (extended)",
    "Buffered TWCV (extended, fine)"
  ),
  order = seq_len(25),
  keep = c(
    TRUE,   # model_based
    TRUE,   # loocv
    TRUE,   # random_unweighted
    TRUE,   # random_iwcv
    TRUE,   # random_twcv
    FALSE,  # random_twcv_extended
    TRUE,   # spatial_unweighted
    FALSE,  # spatial_twcv
    FALSE,  # spatial_twcv_extended
    TRUE,   # knndm_geo_unweighted
    FALSE,  # knndm_geo_dwcv
    FALSE,  # knndm_geo_twcv
    FALSE,  # knndm_geo_twcv_extended
    TRUE,   # knndm_feature_unweighted
    FALSE,  # knndm_feature_dwcv
    FALSE,  # knndm_feature_twcv
    FALSE,  # knndm_feature_extended_unweighted
    FALSE,  # knndm_feature_extended_dwcv
    FALSE,  # knndm_feature_extended_twcv_extended
    TRUE,   # buffered_iwcv
    TRUE,   # buffered_dwcv
    TRUE,   # buffered_twcv
    FALSE,  # buffered_twcv_fine
    FALSE,  # buffered_twcv_extended
    FALSE   # buffered_twcv_extended_fine
  ),
  stringsAsFactors = FALSE
)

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

    data.frame(
      first,
      n = nrow(d),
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

dat_main <- apply_estimator_spec(dat_main, estimator_spec)

dat_main$model <- factor(
  dat_main$model,
  levels = c("rf", "ked"),
  labels = c("RF", "RK")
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

summary_tbl <- summarize_rmse_error(
  dat_main,
  group_vars = c("model", "sampling_design", "scenario", "estimator")
)

summary_estimator <- summarize_rmse_error(
  dat_main,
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

pA <- ggplot(mean_tbl, aes(x = estimator_lab, y = mean_rmse_error)) +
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
save_plot(pA, "sfig2.png", width = 7, height = 9, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Figure B: SD of RMSE estimator error across scenarios
# -------------------------------------------------------------------------

sd_tbl <- mean_tbl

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
save_plot(pSD, "sfig3.png", width = 7, height = 9, fig_dir = fig_dir)
