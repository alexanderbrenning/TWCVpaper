# -------------------------------------------------------------------------
# Simulation study: plot estimator-performance figures
#
# Purpose:
#   Read aggregated simulation-study results, apply user-defined estimator and
#   scenario filters, and generate manuscript figures summarizing estimator
#   bias and variability.
#
# Inputs:
#   - Aggregated result object in `sim_aggregated/analysis_aggregated.rds`
#   - Individual analysis files in `sim_analysis/` for the task-distribution
#     figure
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
analysis_dir <- "sim_analysis"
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
estimator_spec$keep <- estimator_spec$estimator %in% principal_ids

# The main performance figure and the task-distribution figure describe
# the same representative scenario (strong trend, rho = 0.1).
# Set these filters to NULL to pool the respective settings instead.
filter_model <- NULL
filter_sampling_design <- NULL
filter_trend_scenario <- "strong"
filter_eps_range <- 0.1
filter_heteroskedastic <- TRUE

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
# Apply filters
# -------------------------------------------------------------------------

dat <- subset_results(
  est,
  estimators = estimator_spec$estimator[estimator_spec$keep],
  model = filter_model,
  sampling_design = filter_sampling_design,
  trend_scenario = filter_trend_scenario,
  eps_range = filter_eps_range,
  heteroskedastic_eps = filter_heteroskedastic
)

if (nrow(dat) == 0) {
  stop("No rows left after filtering.", call. = FALSE)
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

# -------------------------------------------------------------------------
# Figure 2: joint task distribution in (x1, d) space
# -------------------------------------------------------------------------

meta_rf <- agg$meta[agg$meta$model == "rf", , drop = FALSE]

p7_meta <- meta_rf[
  meta_rf$trend_scenario == "strong" &
    meta_rf$eps_range == 0.1 &
    meta_rf$heteroskedastic_eps == TRUE,
  ,
  drop = FALSE
]

max_files_per_design <- 30

p7_meta <- do.call(
  rbind,
  lapply(split(p7_meta, p7_meta$sampling_design), function(d) {
    d[seq_len(min(nrow(d), max_files_per_design)), , drop = FALSE]
  })
)

p7_files <- file.path(analysis_dir, p7_meta$file)

extract_task_distribution_from_result <- function(res,
                                                  n_grid = 2000,
                                                  n_loocv = 2000,
                                                  n_random = 2000,
                                                  n_spatial = 2000,
                                                  n_buffered = 2000,
                                                  n_knndm = 2000) {
  out <- list()
  k <- 1L

  add_tasks <- function(df, task_type, n_sample) {
    if (is.null(df) || nrow(df) == 0) return(NULL)

    keep <- seq_len(nrow(df))
    if (!is.null(n_sample) && nrow(df) > n_sample) {
      keep <- sample(keep, size = n_sample)
    }

    tmp <- df[keep, c("x1", "d"), drop = FALSE]
    tmp$task_type <- task_type
    tmp
  }

  if (!is.null(res$tasks) && !is.null(res$tasks$grid_tasks)) {
    out[[k]] <- add_tasks(res$tasks$grid_tasks, "Deployment", n_grid); k <- k + 1L
  }
  if (!is.null(res$loocv) && !is.null(res$loocv$losses)) {
    out[[k]] <- add_tasks(res$loocv$losses, "LOO", n_loocv); k <- k + 1L
  }
  if (!is.null(res$cv_random) && !is.null(res$cv_random$losses)) {
    out[[k]] <- add_tasks(res$cv_random$losses, "Random", n_random); k <- k + 1L
  }
  if (!is.null(res$cv_spatial) && !is.null(res$cv_spatial$losses)) {
    out[[k]] <- add_tasks(res$cv_spatial$losses, "LOBO", n_spatial); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_geo) && !is.null(res$cv_knndm_geo$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_geo$losses, "Spatial kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_feature) && !is.null(res$cv_knndm_feature$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_feature$losses, "Feature kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$buffered_loo) &&
      !is.null(res$buffered_loo$results) &&
      !is.null(res$buffered_loo$results$losses)) {
    out[[k]] <- add_tasks(res$buffered_loo$results$losses, "Target-buffered LOO", n_buffered); k <- k + 1L
  }

  out <- out[!vapply(out, is.null, logical(1))]
  if (length(out) == 0) return(NULL)

  task_df <- do.call(rbind, out)
  task_df$sampling_design <- res$meta$sampling_design
  task_df$replicate <- res$meta$replicate
  rownames(task_df) <- NULL
  task_df
}

p7_task_list <- lapply(p7_files, function(f) {
  res <- readRDS(f)
  extract_task_distribution_from_result(res)
})

p7_task_df <- do.call(
  rbind,
  p7_task_list[!vapply(p7_task_list, is.null, logical(1))]
)

p7_task_df$sampling_design <- factor(
  p7_task_df$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

p7_task_df$task_type <- factor(
  p7_task_df$task_type,
  levels = c(
    "Deployment",
    "Target-buffered LOO",
    "Random",
    "LOBO",
    "Spatial kNNDM",
    "Feature kNNDM",
    "LOO"
  )
)

nx <- 30
nd <- 30

x_breaks <- seq(0, 1, length.out = nx + 1)
d_max <- stats::quantile(p7_task_df$d, 0.995, na.rm = TRUE)
d_breaks <- seq(0, d_max, length.out = nd + 1)

p7_task_df <- p7_task_df %>%
  dplyr::filter(is.finite(x1), is.finite(d), d >= 0, d <= d_max) %>%
  dplyr::mutate(
    x_bin = cut(x1, breaks = x_breaks, include.lowest = TRUE, labels = FALSE),
    d_bin = cut(d, breaks = d_breaks, include.lowest = TRUE, labels = FALSE)
  ) %>%
  dplyr::filter(!is.na(x_bin), !is.na(d_bin))

p7_freq <- p7_task_df %>%
  dplyr::group_by(sampling_design, task_type, x_bin, d_bin) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(sampling_design, task_type) %>%
  dplyr::mutate(freq = n / sum(n)) %>%
  dplyr::ungroup()

x_mids <- (x_breaks[-1] + x_breaks[-length(x_breaks)]) / 2
d_mids <- (d_breaks[-1] + d_breaks[-length(d_breaks)]) / 2

p7_freq$x_mid <- x_mids[p7_freq$x_bin]
p7_freq$d_mid <- d_mids[p7_freq$d_bin]

p7 <- ggplot(p7_freq, aes(x = x_mid, y = d_mid, fill = freq)) +
  geom_tile() +
  scale_fill_viridis_c(
    name = "Relative\nfrequency",
    trans = "sqrt"
  ) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  facet_grid(sampling_design ~ task_type) +
  theme_bw() +
  labs(
    x = expression(x[1]),
    y = "Prediction distance d"
  )

# Preserve the full task distribution, then omit only ordinary LOOCV.
save_plot(p7, "sfig_full_tasks.png", width = 9, height = 5, fig_dir = fig_dir)
p7_main <- p7 %+% dplyr::filter(p7_freq, task_type != "LOO")
print(p7_main)
save_plot(p7_main, "fig2.png", width = 9, height = 5, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Figure 3: mean RMSE estimator error with uncertainty bars
# -------------------------------------------------------------------------

mean_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

mean_tbl <- apply_estimator_spec(mean_tbl, estimator_spec)

p2 <- ggplot(mean_tbl, aes(x = estimator_lab, y = mean_rmse_error)) +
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
  facet_grid(model ~ sampling_design) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error"
  )

print(p2)
save_plot(p2, "fig3.png", width = 9, height = 4.5, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Supplementary figure 1: SD of RMSE estimator error
# -------------------------------------------------------------------------

p3 <- ggplot(mean_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point() +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 4), limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  coord_flip() +
  facet_grid(model ~ sampling_design) +
  theme_bw() +
  labs(
    x = NULL,
    y = "SD of RMSE estimator error"
  )

print(p3)
save_plot(p3, "sfig1.png", width = 9, height = 4.5, fig_dir = fig_dir)
