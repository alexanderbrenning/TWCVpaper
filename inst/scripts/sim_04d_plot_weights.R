# -------------------------------------------------------------------------
# Simulation study: weight diagnostics and focal-scenario RMSE error
#
# Purpose:
#   Read aggregated simulation-study results for the focal scenario
#   (strong trend, rho = 0.1), summarize weight diagnostics and mean RMSE
#   estimator error for selected weighted estimators, and generate the
#   supplementary figures used in the manuscript.
#
# Inputs:
#   - `sim_aggregated/analysis_case_weights.rds`
#   - `sim_aggregated/analysis_aggregated.rds`
#
# Outputs:
#   - Figure files written to `sim_figures/`
#   - Optional summary tables written to `sim_aggregated/`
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
library(patchwork)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

agg_file <- file.path("sim_aggregated", "analysis_aggregated.rds")
weight_file <- file.path("sim_aggregated", "analysis_case_weights.rds")
fig_dir <- "sim_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Load aggregated data
# -------------------------------------------------------------------------

agg <- readRDS(agg_file)
est <- agg$estimators
case_raw <- readRDS(weight_file)
# The legacy weight diagnostics summarize individual validation tasks.
# Use cumulative weights over original observations, including unused cases.
stopifnot(all(c("file", "estimator", "case_id", "sum_weight", "n") %in% names(case_raw)))
case_summary <- function(w, id, n) {
  stopifnot(length(unique(n)) == 1L, is.finite(n[1]), n[1] >= length(w),
            !anyNA(id), !anyDuplicated(id), all(is.finite(w)), all(w >= 0), sum(w) > 0)
  w <- c(w, rep(0, n[1] - length(w)))
  w <- w / mean(w)
  summarize_weight_vector(w)
}
meta_cols <- c("file", "estimator", "model", "sampling_design", "trend_scenario", "eps_range", "heteroskedastic_eps")
stopifnot(all(meta_cols %in% names(case_raw)))
wdat_raw <- case_raw |>
  dplyr::group_by(file, estimator) |>
  dplyr::group_modify(function(.x, .y) {
    meta <- .x[1, setdiff(meta_cols, c("file", "estimator")), drop = FALSE]
    dplyr::bind_cols(meta, case_summary(.x$sum_weight, .x$case_id, .x$n))
  }) |>
  dplyr::ungroup()
stopifnot(all(is.finite(wdat_raw$ess_fraction)), all(wdat_raw$ess_fraction <= 1 + 1e-10))

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

# Focal scenario shown in the manuscript
focal_trend_scenario <- "strong"
focal_eps_range <- 0.1
focal_model_for_weights <- "rf"   # use one model only to avoid duplicated weight rows

# Estimator specification:
# - estimator: internal identifier in aggregated results
# - label: display label in figures
# - order: plotting order
# - keep: whether the estimator is currently shown
#
# Current keep-selection matches the manuscript figures.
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
  order = seq_len(25),
  keep = c(
    FALSE,   # model_based
    FALSE,   # loocv
    FALSE,   # random_unweighted
    TRUE,   # random_iwcv
    TRUE,   # random_twcv
    TRUE,  # random_twcv_extended
    FALSE,   # spatial_unweighted
    TRUE,  # spatial_twcv
    TRUE,  # spatial_twcv_extended
    FALSE,   # knndm_geo_unweighted
    TRUE,  # knndm_geo_dwcv
    TRUE,  # knndm_geo_twcv
    TRUE,  # knndm_geo_twcv_extended
    FALSE,   # knndm_feature_unweighted
    TRUE,  # knndm_feature_dwcv
    TRUE,  # knndm_feature_twcv
    TRUE,  # knndm_feature_extended_unweighted
    TRUE,  # knndm_feature_extended_dwcv
    TRUE,  # knndm_feature_extended_twcv_extended
    TRUE,   # buffered_iwcv
    TRUE,   # buffered_dwcv
    TRUE,   # buffered_twcv
    TRUE,  # buffered_twcv_fine
    TRUE,  # buffered_twcv_extended
    TRUE   # buffered_twcv_extended_fine
  ),
  stringsAsFactors = FALSE
)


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

diag_theme <- ggplot2::theme_bw()
box_fill <- "grey85"

# -------------------------------------------------------------------------
# Weight diagnostics: focal scenario
# -------------------------------------------------------------------------

wplot <- subset_results(
  wdat_raw,
  estimators = estimator_spec$estimator[estimator_spec$keep],
  model = focal_model_for_weights,
  trend_scenario = focal_trend_scenario,
  eps_range = focal_eps_range
)

if (nrow(wplot) == 0) {
  stop("No weight rows found for the focal scenario.", call. = FALSE)
}

wplot <- apply_estimator_spec(wplot, estimator_spec)
# Drop CV only from weight-diagnostic labels; retain it in RMSE plots.
weight_labels <- function(x) {
  x <- gsub("LOBOCV", "LOBO", x, fixed = TRUE)
  x <- gsub("LOOCV", "LOO", x, fixed = TRUE)
  sub(" CV(?= |$)", "", x, perl = TRUE)
}
wplot$estimator_lab <- factor(
  weight_labels(as.character(wplot$estimator_lab)),
  levels = weight_labels(levels(wplot$estimator_lab))
)

wplot$sampling_design <- factor(
  wplot$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

# -------------------------------------------------------------------------
# Figure sfig4a: ESS fraction
# -------------------------------------------------------------------------

p_ess <- ggplot(wplot, aes(x = estimator_lab, y = ess_fraction)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip() +
  facet_grid(. ~ sampling_design) +
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  diag_theme +
  labs(
    x = NULL,
    y = "Case ESS / n"
  )

print(p_ess)
save_plot(p_ess, "sfig4a.png", width = 10, height = 5, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Figure sfig4b: 95th-percentile weight
# -------------------------------------------------------------------------

p_q95 <- ggplot(wplot, aes(x = estimator_lab, y = q95_weight)) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip() +
  facet_grid(. ~ sampling_design) +
  scale_y_continuous(breaks = c(1, 2, 4, 6), labels = c("1", "2", "4", "6")) +
  diag_theme +
  labs(
    x = NULL,
    y = "95th percentile relative case weight"
  )

print(p_q95)
save_plot(p_q95, "sfig4b.png", width = 10, height = 5, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Mean RMSE estimator error: focal scenario
# -------------------------------------------------------------------------

dat <- subset_results(
  est,
  estimators = estimator_spec$estimator[estimator_spec$keep],
  trend_scenario = focal_trend_scenario,
  eps_range = focal_eps_range
)

if (nrow(dat) == 0) {
  stop("No estimator rows found for the focal scenario.", call. = FALSE)
}

dat <- apply_estimator_spec(dat, estimator_spec)

dat$model <- factor(
  dat$model,
  levels = c("rf", "ked"),
  labels = c("Random forest", "Heteroskedastic regression-kriging")
)

dat$sampling_design <- factor(
  dat$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

mean_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

mean_tbl <- apply_estimator_spec(mean_tbl, estimator_spec)

# -------------------------------------------------------------------------
# Optional model-specific versions
# -------------------------------------------------------------------------

sel_rf <- mean_tbl$model == "Random forest"
p4c <- ggplot(mean_tbl[sel_rf, , drop = FALSE], aes(x = estimator_lab, y = mean_rmse_error)) +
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
  scale_y_continuous() +
  facet_grid(model ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error"
  )

print(p4c)

sel_ked <- mean_tbl$model == "Heteroskedastic regression-kriging"
p4d <- ggplot(mean_tbl[sel_ked, , drop = FALSE], aes(x = estimator_lab, y = mean_rmse_error)) +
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
  scale_y_continuous() +
  facet_grid(model ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error"
  )

print(p4d)

# -------------------------------------------------------------------------
# Combined supplementary figure
# -------------------------------------------------------------------------

combined_sfig4 <- p_ess / p_q95 / p4c / p4d

print(combined_sfig4)
save_plot(combined_sfig4, "sfig4.png", width = 10, height = 15, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Optional summary tables
# -------------------------------------------------------------------------

saveRDS(
  mean_tbl,
  file.path("sim_aggregated", "focal_scenario_mean_rmse_error.rds")
)

saveRDS(
  wplot,
  file.path("sim_aggregated", "focal_scenario_weight_diagnostics.rds")
)

# Compact publication version; retain the original four-panel plot.
save_plot(p_ess / p_q95, "sfig4_compact.png", width = 10, height = 8, fig_dir = fig_dir)
