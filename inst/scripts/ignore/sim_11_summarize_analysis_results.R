# ============================================================
# 04_summarize_analysis_results.R
# Summaries and figures from aggregated analysis results
# ============================================================

source("../load_functions.R", chdir = TRUE, keep.source = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

agg_file <- file.path("aggregated", "analysis_aggregated.rds")
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

agg <- readRDS(agg_file)
est <- agg$estimators

# ------------------------------------------------------------
# User-tunable filters
# ------------------------------------------------------------

# estimators_of_interest <- c(
#   "model_based",
#   "loocv",
#
#   "random_unweighted",
#   "random_twcv",
#   "random_twcv_extended",
#
#   "spatial_unweighted",
#   "spatial_twcv",
#   "spatial_twcv_extended",
#
#   "buffered_dwcv",
#   "buffered_twcv",
#   "buffered_twcv_fine",
#   "buffered_twcv_extended",
#   "buffered_twcv_extended_fine",
#
#   "knndm_geo_unweighted",
#   "knndm_geo_dwcv",
#   "knndm_geo_twcv",
#   "knndm_geo_twcv_extended",
#
#   "knndm_feature_unweighted",
#   "knndm_feature_dwcv",
#   "knndm_feature_twcv",
#
#   "knndm_feature_extended_unweighted",
#   "knndm_feature_extended_dwcv",
#   "knndm_feature_extended_twcv_extended"
# )

estimators_of_interest <- c(
  "model_based",
  "loocv",

  "random_unweighted",
  "random_iwcv",
  "random_twcv",
  "random_twcv_extended",

  "spatial_unweighted",
  # "spatial_twcv",
  # "spatial_twcv_extended",

  "knndm_geo_unweighted",
  # "knndm_geo_dwcv",
  # "knndm_geo_twcv",
  # "knndm_geo_twcv_extended",

  "knndm_feature_unweighted",
  # "knndm_feature_dwcv",
  # "knndm_feature_twcv",

  "knndm_feature_extended_unweighted",
  # "knndm_feature_extended_dwcv",
  # "knndm_feature_extended_twcv_extended",

  "buffered_iwcv",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_twcv_fine",
  "buffered_twcv_extended",
  "buffered_twcv_extended_fine"
)

# Example filters; set to NULL to keep all
filter_model <- NULL
filter_sampling_design <- NULL
filter_trend_scenario <- NULL
filter_eps_range <- NULL
filter_heteroskedastic <- NULL

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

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

summarize_rmse_error <- function(x,
                                 group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")) {
  split_idx <- interaction(x[, group_vars], drop = TRUE, lex.order = TRUE)
  pieces <- split(x, split_idx)

  out <- lapply(pieces, function(d) {
    first <- d[1, group_vars, drop = FALSE]

    data.frame(
      first,
      n = nrow(d),
      mean_rmse_error = mean(d$rmse_error, na.rm = TRUE),
      median_rmse_error = median(d$rmse_error, na.rm = TRUE),
      sd_rmse_error = sd(d$rmse_error, na.rm = TRUE),
      mad_rmse_error = median(abs(d$rmse_error), na.rm = TRUE),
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

# ------------------------------------------------------------
# Apply filters
# ------------------------------------------------------------

dat <- subset_results(
  est,
  estimators = estimators_of_interest,
  model = filter_model,
  sampling_design = filter_sampling_design,
  trend_scenario = filter_trend_scenario,
  eps_range = filter_eps_range,
  heteroskedastic_eps = filter_heteroskedastic
)

if (nrow(dat) == 0) {
  stop("No rows left after filtering.")
}

estimator_levels <- c(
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
)

estimator_labels <- c(
  model_based = "Model-based",
  loocv = "LOOCV",

  random_unweighted = "Random CV",
  random_iwcv = "Random IWCV (extended)",
  random_twcv = "Random TWCV",
  random_twcv_extended = "Random TWCV (extended)",

  spatial_unweighted = "Spatial CV",
  spatial_twcv = "Spatial TWCV",
  spatial_twcv_extended = "Spatial TWCV (extended)",

  knndm_geo_unweighted = "Geo kNNDM",
  knndm_geo_dwcv = "Geo kNNDM + DWCV",
  knndm_geo_twcv = "Geo kNNDM + TWCV",
  knndm_geo_twcv_extended = "Geo kNNDM + TWCV (extended)",

  knndm_feature_unweighted = "Feature kNNDM",
  knndm_feature_dwcv = "Feature kNNDM + DWCV",
  knndm_feature_twcv = "Feature kNNDM + TWCV",

  knndm_feature_extended_unweighted = "Feature kNNDM (extended)",
  knndm_feature_extended_dwcv = "Feature kNNDM (extended) + DWCV",
  knndm_feature_extended_twcv_extended = "Feature kNNDM (extended) + TWCV (extended)",

  buffered_iwcv = "Buffered IWCV (extended)",
  buffered_dwcv = "Buffered DWCV",
  buffered_twcv = "Buffered TWCV",
  buffered_twcv_fine = "Buffered TWCV (fine)",
  buffered_twcv_extended = "Buffered TWCV (extended)",
  buffered_twcv_extended_fine = "Buffered TWCV (extended, fine)"
)

dat$estimator <- factor(dat$estimator, levels = estimator_levels)

dat$model <- factor(
  dat$model,
  levels = c("rf", "ked_het_x1"),
  labels = c("Random forest", "Regression-kriging")
)

dat$sampling_design <- factor(
  dat$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

# ------------------------------------------------------------
# Summary tables
# ------------------------------------------------------------

summary_tbl <- summarize_rmse_error(dat)
write.csv(summary_tbl, file.path("aggregated", "rmse_error_summary.csv"), row.names = FALSE)

summary_estimator <- summarize_rmse_error(
  dat,
  group_vars = c("model", "estimator")
)
write.csv(summary_estimator, file.path("aggregated", "rmse_error_summary_by_estimator.csv"), row.names = FALSE)

# ------------------------------------------------------------
# Figure 1:
# RMSE estimator error by estimator, faceted by sampling design
# ------------------------------------------------------------

p1_dat <- dat
p1_dat$estimator_lab <- factor(
  estimator_labels[as.character(p1_dat$estimator)],
  levels = estimator_labels[estimator_levels]
)

p1 <- ggplot(p1_dat, aes(x = estimator_lab, y = rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  coord_flip() +
  facet_grid(model ~ sampling_design) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "RMSE estimator error",
    title = "RMSE estimator error by validation design"
  )

print(p1)
save_plot(p1, "fig_rmse_error_boxplot.png", width = 12, height = 8)

# ------------------------------------------------------------
# Figure 2:
# Mean RMSE estimator error with uncertainty bars
# ------------------------------------------------------------

mean_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

mean_tbl$estimator_lab <- factor(
  estimator_labels[as.character(mean_tbl$estimator)],
  levels = estimator_labels[estimator_levels]
)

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
  # theme(
  #   panel.spacing = grid::unit(1.2, "lines")
  # ) +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error",
    title = "Mean RMSE estimator error across simulations"
  )

print(p2)
save_plot(p2, "fig_mean_rmse_error.png", width = 12, height = 8)


# ------------------------------------------------------------
# Figure 3:
# Standard deviation of RMSE estimator error across simulations
# ------------------------------------------------------------

# ------------------------------------------------------------
# Figure 3:
# Standard deviation of RMSE estimator error across simulations
# ------------------------------------------------------------

# LaTeX:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sd_rmse_error.png}
# \caption{
# Standard deviation of RMSE estimator error across simulation replicates for the focal simulation scenario.
# This figure complements the corresponding mean RMSE estimator error plot by summarizing the variability of each estimator across repeated simulations.
# Larger values indicate less stable performance estimation.
# Panels compare predictive models and sampling designs.
# }
# \label{fig:sim_sd_rmse_error}
# \end{figure}

p3 <- ggplot(mean_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point() +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  coord_flip() +
  facet_grid(model ~ sampling_design) +
  theme_bw() +
  # theme(
  #   panel.spacing = grid::unit(1.2, "lines")
  # ) +
  labs(
    x = NULL,
    y = "SD of RMSE estimator error",
    title = "Variability of RMSE estimator error across simulations"
  )

print(p3)
save_plot(p3, "fig_sd_rmse_error.png", width = 12, height = 8)



# ------------------------------------------------------------
# Figure 3:
# RMSE estimator error vs distance discrepancy
# ------------------------------------------------------------

p3_estimators <- c(
  "loocv",
  "random_unweighted",
  "spatial_unweighted",
  "buffered_twcv",
  "knndm_geo_unweighted",
  "knndm_feature_unweighted",
  "knndm_feature_extended_unweighted"
)

p3_dat <- subset_results(dat, estimators = p3_estimators)

p3_dat$estimator_lab <- factor(
  estimator_labels[as.character(p3_dat$estimator)],
  levels = estimator_labels[p3_estimators]
)

p3 <- ggplot(p3_dat, aes(x = w1_over_mean_grid, y = rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = 0.25, size = 0.9) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  facet_grid(model ~ estimator_lab) +
  theme_minimal() +
  labs(
    x = "Normalized Wasserstein distance",
    y = "RMSE estimator error",
    title = "RMSE estimator error vs. distance-distribution discrepancy"
  )

print(p3)
save_plot(p3, "fig_rmse_error_vs_w1.png", width = 14, height = 6)

# ------------------------------------------------------------
# Figure 4:
# RMSE estimator error vs distance discrepancy by sampling design
# ------------------------------------------------------------

scenario_dat <- subset_results(
  dat,
  estimators = estimators_of_interest,
  model = filter_model,
  trend_scenario = filter_trend_scenario,
  eps_range = filter_eps_range,
  heteroskedastic_eps = filter_heteroskedastic
)

scenario_dat$estimator_lab <- estimator_labels[as.character(scenario_dat$estimator)]

p4 <- ggplot(scenario_dat, aes(x = w1_over_mean_grid, y = rmse_error, color = sampling_design)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_smooth(method = "lm", se = FALSE) +
  facet_grid(model ~ estimator_lab) +
  theme_minimal() +
  labs(
    x = "Normalized Wasserstein distance",
    y = "RMSE estimator error",
    title = "RMSE estimator error vs distance discrepancy by sampling design"
  )

print(p4)
save_plot(p4, "fig_rmse_error_vs_w1_by_sampling_design.png", width = 16, height = 8)

# ------------------------------------------------------------
# Figure 5:
# Support deficiency diagnostic
# ------------------------------------------------------------

support_estimators <- c(
  "loocv",
  "random_unweighted",
  "spatial_unweighted",
  "knndm_geo_unweighted",
  "knndm_feature_unweighted",
  "knndm_feature_extended_unweighted"
)

dat_support <- dat[dat$estimator %in% support_estimators, , drop = FALSE]
dat_support$estimator_lab <- factor(
  estimator_labels[as.character(dat_support$estimator)],
  levels = estimator_labels[support_estimators]
)

p5 <- ggplot(dat_support, aes(x = frac_grid_above_max_est, y = rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = 0.35, size = 0.9) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  facet_grid(model ~ estimator_lab) +
  theme_minimal() +
  labs(
    x = "Fraction of deployment distances above estimator support",
    y = "RMSE estimator error",
    title = "RMSE error vs. support deficiency"
  )

print(p5)
save_plot(p5, "fig_rmse_error_vs_support_deficiency.png", width = 14, height = 6)

# ------------------------------------------------------------
# Figure 6:
# Distance discrepancy itself by design
# ------------------------------------------------------------

dat_dist <- dat[
  dat$estimator %in% c(
    "loocv",
    "random_unweighted",
    "spatial_unweighted",
    "buffered_twcv",
    "knndm_geo_unweighted",
    "knndm_feature_unweighted",
    "knndm_feature_extended_unweighted"
  ),
  ,
  drop = FALSE
]

dat_dist$estimator_lab <- factor(
  estimator_labels[as.character(dat_dist$estimator)],
  levels = estimator_labels[c(
    "loocv",
    "random_unweighted",
    "spatial_unweighted",
    "buffered_twcv",
    "knndm_geo_unweighted",
    "knndm_feature_unweighted",
    "knndm_feature_extended_unweighted"
  )]
)

p6 <- ggplot(dat_dist, aes(x = estimator_lab, y = w1_over_mean_grid)) +
  geom_violin(trim = FALSE, scale = "width", alpha = 0.35) +
  geom_boxplot(width = 0.15, outlier.size = 0.35) +
  coord_flip() +
  facet_grid(model ~ sampling_design) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "Normalized Wasserstein distance",
    title = "Distance-distribution discrepancy by validation design"
  )

print(p6)
save_plot(p6, "fig_w1_by_estimator.png", width = 12, height = 8)

# ------------------------------------------------------------
# Figure p7: joint task distribution in (x1, d) space
# using relative frequencies within each panel
# ------------------------------------------------------------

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

p7_files <- file.path("analysis", p7_meta$file)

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
    out[[k]] <- add_tasks(res$loocv$losses, "LOOCV", n_loocv); k <- k + 1L
  }
  if (!is.null(res$cv_random) && !is.null(res$cv_random$losses)) {
    out[[k]] <- add_tasks(res$cv_random$losses, "Random CV", n_random); k <- k + 1L
  }
  if (!is.null(res$cv_spatial) && !is.null(res$cv_spatial$losses)) {
    out[[k]] <- add_tasks(res$cv_spatial$losses, "Spatial CV", n_spatial); k <- k + 1L
  }
  if (!is.null(res$buffered_loo) &&
      !is.null(res$buffered_loo$results) &&
      !is.null(res$buffered_loo$results$losses)) {
    out[[k]] <- add_tasks(res$buffered_loo$results$losses, "Buffered LOO", n_buffered); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_geo) && !is.null(res$cv_knndm_geo$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_geo$losses, "Geo kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_feature) && !is.null(res$cv_knndm_feature$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_feature$losses, "Feature kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_feature_extended) &&
      !is.null(res$cv_knndm_feature_extended$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_feature_extended$losses, "Feature kNNDM (extended)", n_knndm); k <- k + 1L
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
    "LOOCV",
    "Random CV",
    "Spatial CV",
    "Buffered LOO",
    "Geo kNNDM",
    "Feature kNNDM",
    "Feature kNNDM (extended)"
  )
)

nx <- 30
nd <- 30

x_breaks <- seq(0, 1, length.out = nx + 1)
d_max <- quantile(p7_task_df$d, 0.995, na.rm = TRUE)
d_breaks <- seq(0, d_max, length.out = nd + 1)

p7_task_df <- p7_task_df %>%
  filter(is.finite(x1), is.finite(d), d >= 0, d <= d_max) %>%
  mutate(
    x_bin = cut(x1, breaks = x_breaks, include.lowest = TRUE, labels = FALSE),
    d_bin = cut(d, breaks = d_breaks, include.lowest = TRUE, labels = FALSE)
  ) %>%
  filter(!is.na(x_bin), !is.na(d_bin))

p7_freq <- p7_task_df %>%
  group_by(sampling_design, task_type, x_bin, d_bin) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(sampling_design, task_type) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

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
  facet_grid(sampling_design ~ task_type) +
  theme_bw() +
  labs(
    x = expression(x[1]),
    y = "Prediction distance d",
    title = "Joint task distribution in (x1, d) space",
    subtitle = "Relative frequencies within each panel"
  )

print(p7)
save_plot(p7, "fig_p7_joint_task_distribution_freq.png", width = 18, height = 7)

# ------------------------------------------------------------
# Figure p7b: joint task distribution in (x1, d) space
# using 2D kernel density
# ------------------------------------------------------------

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

p7_files <- file.path("analysis", p7_meta$file)

p7_task_list <- lapply(p7_files, function(f) {
  res <- readRDS(f)
  extract_task_distribution_from_result(res, n_buffered = 4000)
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
    "LOOCV",
    "Random CV",
    "Spatial CV",
    "Buffered LOO",
    "Geo kNNDM",
    "Feature kNNDM",
    "Feature kNNDM (extended)"
  )
)

d_max <- quantile(p7_task_df$d, 0.995, na.rm = TRUE)

p7_task_df <- p7_task_df %>%
  filter(is.finite(x1), is.finite(d), x1 >= 0, x1 <= 1, d >= 0, d <= d_max)

p7_kde <- ggplot(p7_task_df, aes(x = x1, y = d)) +
  stat_density_2d_filled(
    contour_var = "density",
    breaks = c(0.1, 0.5, 1, 2, 5, 10, 20, 40, 60),
    n = 150
  ) +
  scale_fill_viridis_d(
    name = "Density level",
    direction = 1,
    drop = TRUE
  ) +
  facet_grid(sampling_design ~ task_type) +
  coord_cartesian(
    ylim = c(0, quantile(p7_task_df$d, 0.995, na.rm = TRUE))
  ) +
  theme_minimal() +
  labs(
    x = expression(x[1]),
    y = "Prediction distance d",
    title = "Joint task distribution in (x1, d) space",
    subtitle = "2D kernel density estimate"
  )

print(p7_kde)
save_plot(p7_kde, "fig_p7_joint_task_distribution_kde.png", width = 18, height = 7)

message("Summary script finished.")
