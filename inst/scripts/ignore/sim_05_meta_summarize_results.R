# ============================================================
# 04_summarize_analysis_results_all_scenarios.R
# Summaries and figures across simulation scenarios
# ============================================================

source("../load_functions.R", chdir = TRUE, keep.source = TRUE)

suppressPackageStartupMessages({
  library(ggplot2)
})

agg_file <- file.path("aggregated", "analysis_aggregated.rds")
fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

agg <- readRDS(agg_file)
est <- agg$estimators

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
# Main estimator selection
# ------------------------------------------------------------

estimators_main <- c(
  "model_based",
  "loocv",
  "random_unweighted",
  "random_iwcv",
  "random_twcv",
  "spatial_unweighted",
  "spatial_twcv",
  "buffered_iwcv",
  "buffered_dwcv",
  "buffered_twcv"
)

estimator_levels <- estimators_main

estimator_labels <- c(
  model_based = "Model-based",
  loocv = "LOOCV",
  random_unweighted = "Random CV",
  random_iwcv = "Random IWCV",
  random_twcv = "Random TWCV",
  spatial_unweighted = "Spatial CV",
  spatial_twcv = "Spatial TWCV",
  buffered_iwcv = "Buffered IWCV",
  buffered_dwcv = "Buffered DWCV",
  buffered_twcv = "Buffered TWCV"
)

# ------------------------------------------------------------
# Prepare analysis table
# ------------------------------------------------------------

dat_main <- subset_results(est, estimators = estimators_main)

dat_main$model <- factor(
  dat_main$model,
  levels = c("rf", "ked", "ked_het_x1"),
  labels = c("RF", "RK", "HRK")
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

dat_main$estimator_lab <- factor(
  estimator_labels[as.character(dat_main$estimator)],
  levels = estimator_labels[estimator_levels]
)

# ------------------------------------------------------------
# Summary tables
# ------------------------------------------------------------

summary_tbl <- summarize_rmse_error(
  dat_main,
  group_vars = c("model", "sampling_design", "scenario", "estimator")
)
write.csv(summary_tbl, file.path("aggregated", "rmse_error_summary_all_scenarios.csv"), row.names = FALSE)

summary_estimator <- summarize_rmse_error(
  dat_main,
  group_vars = c("model", "estimator")
)
write.csv(summary_estimator, file.path("aggregated", "rmse_error_summary_by_estimator.csv"), row.names = FALSE)

# ------------------------------------------------------------
# Figure A:
# Mean RMSE estimator error across scenarios
# ------------------------------------------------------------

# LaTeX:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sim_mean_rmse_error_all_scenarios.png}
# \caption{
# Mean RMSE estimator error across simulation scenarios for the main validation estimators.
# Points show the mean difference between estimated and true deployment RMSE across simulation replicates,
# and error bars indicate approximate 95\% confidence intervals for the mean.
# Panels compare predictive models, sampling designs, and scenario settings.
# Values above zero indicate pessimistic estimation, whereas values below zero indicate optimistic estimation.
# }
# \label{fig:sim_mean_rmse_error_all_scenarios}
# \end{figure}

mean_tbl <- summarize_rmse_error(
  dat_main,
  group_vars = c("model", "sampling_design", "scenario", "estimator")
)

mean_tbl$estimator_lab <- factor(
  estimator_labels[as.character(mean_tbl$estimator)],
  levels = estimator_labels[estimator_levels]
)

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
  theme_minimal() +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error",
    title = "Mean RMSE estimator error across simulation scenarios"
  )

print(pA)
save_plot(pA, "fig_sim_mean_rmse_error_all_scenarios.png", width = 12, height = 10)

# ------------------------------------------------------------
# Figure B:
# Standard deviation of RMSE estimator error across scenarios
# ------------------------------------------------------------

# LaTeX:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sim_sd_rmse_error_all_scenarios.png}
# \caption{
# Standard deviation of RMSE estimator error across simulation replicates for the main validation estimators.
# This figure summarizes the variability of the estimators across repeated simulations and is complementary
# to the corresponding figure of mean RMSE estimator error.
# Larger values indicate less stable performance estimation across replicates.
# }
# \label{fig:sim_sd_rmse_error_all_scenarios}
# \end{figure}

sd_tbl <- mean_tbl

pSD <- ggplot(sd_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_point() +
  coord_flip() +
  facet_grid(model + scenario ~ sampling_design) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "SD of RMSE estimator error",
    title = "Variability of RMSE estimator error across simulation scenarios"
  )

print(pSD)
save_plot(pSD, "fig_sim_sd_rmse_error_all_scenarios.png", width = 12, height = 10)

# ------------------------------------------------------------
# Figure C:
# Distribution of RMSE estimator error across scenarios
# ------------------------------------------------------------

# LaTeX:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sim_rmse_error_boxplots_all_scenarios.png}
# \caption{
# Distribution of RMSE estimator error across simulation replicates for the main validation estimators.
# Boxplots summarize the spread and asymmetry of estimator errors across repeated simulations,
# stratified by predictive model, sampling design, and scenario setting.
# }
# \label{fig:sim_rmse_error_boxplots_all_scenarios}
# \end{figure}

pB <- ggplot(dat_main, aes(x = estimator_lab, y = rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  coord_flip() +
  facet_grid(model + scenario ~ sampling_design) +
  theme_minimal() +
  labs(
    x = NULL,
    y = "RMSE estimator error",
    title = "Distribution of RMSE estimator error across simulation scenarios"
  )

print(pB)
save_plot(pB, "fig_sim_rmse_error_boxplots_all_scenarios.png", width = 12, height = 10)

# ------------------------------------------------------------
# Figure D:
# RMSE estimator error vs distance-distribution discrepancy
# ------------------------------------------------------------

# LaTeX:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sim_rmse_error_vs_w1_all_scenarios.png}
# \caption{
# Relationship between RMSE estimator error and normalized Wasserstein distance between validation-task
# and deployment-task distance distributions across simulation scenarios.
# Points represent individual simulation replicates and colors indicate sampling designs.
# The figure highlights the extent to which mismatch in prediction-distance distributions is associated
# with optimistic or pessimistic performance estimation.
# }
# \label{fig:sim_rmse_error_vs_w1_all_scenarios}
# \end{figure}

dat_mech <- dat_main
dat_mech$estimator_lab <- factor(
  estimator_labels[as.character(dat_mech$estimator)],
  levels = estimator_labels[estimator_levels]
)

pC <- ggplot(dat_mech, aes(x = w1_over_mean_grid, y = rmse_error, color = sampling_design)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(alpha = 0.35, size = 0.9) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  facet_grid(model + scenario ~ estimator_lab) +
  theme_minimal() +
  labs(
    x = "Normalized Wasserstein distance",
    y = "RMSE estimator error",
    title = "RMSE estimator error vs. distance-distribution discrepancy"
  )

print(pC)
save_plot(pC, "fig_sim_rmse_error_vs_w1_all_scenarios.png", width = 14, height = 10)

message("Summary script finished.")
