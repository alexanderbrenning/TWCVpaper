
source("../load_functions.R", chdir = TRUE, keep.source = TRUE)
source("../evaluation-functions/weights.R")

suppressPackageStartupMessages({
  library(ggplot2)
})

fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

wdat <- readRDS(file.path("aggregated", "analysis_weight_diagnostics.rds"))

# optional filtering
weight_estimators_of_interest <- c(
  "random_dwcv",
  "random_twcv",
  #"random_twcv_fine",
  #"random_twcv_extended",
  #"random_twcv_extended_fine",
  "spatial_dwcv",
  "spatial_twcv",
  #"spatial_twcv_fine",
  #"spatial_twcv_extended",
  #"spatial_twcv_extended_fine",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_twcv_fine",
  "buffered_twcv_extended",
  "buffered_twcv_extended_fine"
)

wdat <- wdat[wdat$estimator %in% weight_estimators_of_interest, , drop = FALSE]

# labels
wdat$model <- factor(
  wdat$model,
  levels = c("rf", "ked", "ked_het_x1"),
  labels = c("Random forest", "Regression kriging", "Regression kriging")
)

wdat$sampling_design <- factor(
  wdat$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

wdat$scenario <- factor(
  paste0(
    ifelse(wdat$trend_scenario == "weak", "Weak trend", "Strong trend"),
    "\n",
    "\u03c1 = ", wdat$eps_range
  )
)

wdat <- wdat[ wdat$model == "Random forest" , ]







# LaTeX caption:
# \caption{
# Effective sample size (ESS) as a fraction of the number of weighted validation tasks for different weighting schemes across simulation scenarios. 
# Lower ESS fractions indicate stronger concentration of weight on a small number of tasks and hence greater potential instability of the weighted estimator. 
# TWCV--extended and fine-binned variants generally produce smaller ESS fractions than standard TWCV, reflecting the increased difficulty of balancing richer task representations.
# }
# \label{fig:sim_ess_fraction}

wdat$estimator_lab <- factor(wdat$estimator, levels = unique(wdat$estimator))

p_ess <- ggplot(wdat, aes(x = estimator_lab, y = ess_fraction)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  coord_flip() +
  facet_grid(# model + 
               scenario ~ sampling_design) +
  # theme_minimal() +
  theme_bw() +
  labs(
    x = NULL,
    y = "ESS / n",
    title = "Effective sample size fraction across weighting schemes"
  )

print(p_ess)
save_plot(p_ess, "fig_sim_ess_fraction.png", width = 12, height = 10)






# LaTeX caption:
# \caption{
# Distribution of maximum normalized weights across simulation replicates for different weighting schemes. 
# Large maximum weights indicate that a small number of validation tasks dominate the weighted estimator. 
# Extended and fine-binned TWCV variants tend to produce more extreme weights than standard TWCV, especially under clustered and preferential sampling.
# }
# \label{fig:sim_max_weight}

p_maxw <- ggplot(wdat, aes(x = estimator_lab, y = max_weight)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  coord_flip() +
  facet_grid(# model + 
               scenario ~ sampling_design) +
  # theme_minimal() +
  theme_bw() +
  labs(
    x = NULL,
    y = "Maximum normalized weight",
    title = "Maximum balancing weight across weighting schemes"
  )

print(p_maxw)
save_plot(p_maxw, "fig_sim_max_weight.png", width = 12, height = 10)





# LaTeX caption:
# \caption{
# Gini coefficients of balancing weights across simulation scenarios. 
# Higher values indicate stronger inequality in the weight distribution and therefore less stable weighted estimators. 
# The figure summarizes how the concentration of balancing weights changes with balancing dimensionality, binning resolution, sampling design, and prediction model.
# }
# \label{fig:sim_weight_gini}

p_gini <- ggplot(wdat, aes(x = estimator_lab, y = gini)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  coord_flip() +
  facet_grid(# model + 
               scenario ~ sampling_design) +
  # theme_minimal() +
  theme_bw() +
  labs(
    x = NULL,
    y = "Gini coefficient",
    title = "Concentration of balancing weights"
  )

print(p_gini)
save_plot(p_gini, "fig_sim_weight_gini.png", width = 12, height = 10)









# ============================================================
# Figure: bias--stability trade-off across weighting schemes
# ============================================================

# This figure combines RMSE estimator error with weight-stability
# diagnostics. It uses the raw aggregated tables for merging, and
# applies human-readable labels only after the merge.

# ------------------------------------------------------------
# Load raw aggregated tables
# ------------------------------------------------------------

agg <- readRDS(file.path("aggregated", "analysis_aggregated.rds"))
est_raw <- agg$estimators
wdat_raw <- readRDS(file.path("aggregated", "analysis_weight_diagnostics.rds"))

# ------------------------------------------------------------
# Harmonize model names if needed
# ------------------------------------------------------------

est_raw$model[est_raw$model == "ked"] <- "ked_het_x1"
wdat_raw$model[wdat_raw$model == "ked"] <- "ked_het_x1"

# ------------------------------------------------------------
# Restrict to estimators that actually have weight diagnostics
# ------------------------------------------------------------

trade_estimators <- unique(wdat_raw$estimator)

trade_dat <- merge(
  est_raw[est_raw$estimator %in% trade_estimators, , drop = FALSE],
  wdat_raw[, c("file", "model", "sampling_design", "trend_scenario", "eps_range",
               "heteroskedastic_eps", "estimator", "ess_fraction", "max_weight", "gini")],
  by = c("file", "model", "sampling_design", "trend_scenario", "eps_range",
         "heteroskedastic_eps", "estimator"),
  all = FALSE
)

if (nrow(trade_dat) == 0) {
  stop("trade_dat has 0 rows after merging. Check key columns and estimator names.")
}

# ------------------------------------------------------------
# Summarize bias and stability by scenario
# ------------------------------------------------------------

trade_sum <- summarize_rmse_error(
  trade_dat,
  group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")
)

w_sum <- summarize_weight_diagnostics(
  wdat_raw[wdat_raw$estimator %in% trade_estimators, , drop = FALSE],
  group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")
)

trade_sum2 <- merge(
  trade_sum,
  w_sum,
  by = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator"),
  all = FALSE
)

if (nrow(trade_sum2) == 0) {
  stop("trade_sum2 has 0 rows after merging summaries.")
}

# ------------------------------------------------------------
# Labels
# ------------------------------------------------------------

trade_sum2$model <- factor(
  trade_sum2$model,
  levels = c("rf", "ked_het_x1"),
  labels = c("Random forest", "Regression kriging")
)

trade_sum2$sampling_design <- factor(
  trade_sum2$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

trade_sum2$scenario <- factor(
  paste0(
    ifelse(trade_sum2$trend_scenario == "weak", "Weak trend", "Strong trend"),
    "\n",
    "\u03c1 = ", trade_sum2$eps_range
  )
)

estimator_labels <- c(
  random_dwcv = "Random DWCV",
  random_twcv = "Random TWCV",
  random_twcv_fine = "Random TWCV-fine",
  random_twcv_extended = "Random TWCV-extended",
  random_twcv_extended_fine = "Random TWCV-extended-fine",
  spatial_dwcv = "Spatial DWCV",
  spatial_twcv = "Spatial TWCV",
  spatial_twcv_fine = "Spatial TWCV-fine",
  spatial_twcv_extended = "Spatial TWCV-extended",
  spatial_twcv_extended_fine = "Spatial TWCV-extended-fine",
  buffered_dwcv = "Buffered DWCV",
  buffered_twcv = "Buffered TWCV",
  buffered_twcv_fine = "Buffered TWCV-fine",
  buffered_twcv_extended = "Buffered TWCV-extended",
  buffered_twcv_extended_fine = "Buffered TWCV-extended-fine"
)

trade_sum2$estimator_lab <- estimator_labels[trade_sum2$estimator]
trade_sum2$estimator_lab[is.na(trade_sum2$estimator_lab)] <- trade_sum2$estimator

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------

# LaTeX caption:
# \caption{
# Trade-off between bias and stability of weighted uncertainty estimators across simulation scenarios.
# The horizontal axis shows the absolute mean RMSE estimator error, and the vertical axis shows the mean effective sample size (ESS) as a fraction of the number of weighted validation tasks.
# Points closer to the lower left combine low bias with stable weights, whereas movement towards lower ESS indicates increasing instability of the weighting scheme.
# The figure highlights how richer balancing specifications and finer discretization can reduce bias in some settings but may also lead to more concentrated weights and reduced estimator stability.
# }
# \label{fig:sim_bias_stability_tradeoff}

p_trade <- ggplot(
  trade_sum2,
  aes(
    x = abs(mean_rmse_error),
    y = mean_ess_fraction,
    label = estimator_lab
  )
) +
  geom_point(size = 2) +
  facet_grid(# model + 
               scenario ~ sampling_design) +
  # theme_minimal() +
  theme_bw() +
  labs(
    x = "|Mean RMSE estimator error|",
    y = "Mean ESS / n",
    title = "Bias--stability trade-off across weighting schemes"
  )

print(p_trade)
save_plot(p_trade, "fig_sim_bias_stability_tradeoff.png", width = 12, height = 10)

# ------------------------------------------------------------
# Optional: labeled version for inspection
# ------------------------------------------------------------

p_trade_labeled <- ggplot(
  trade_sum2,
  aes(
    x = abs(mean_rmse_error),
    y = mean_ess_fraction,
    label = estimator_lab
  )
) +
  geom_point(size = 2) +
  geom_text(size = 2.5, nudge_y = 0.01, check_overlap = TRUE) +
  facet_grid(# model + 
               scenario ~ sampling_design) +
  # theme_minimal() +
  theme_bw() +
  labs(
    x = "|Mean RMSE estimator error|",
    y = "Mean ESS / n",
    title = "Bias--stability trade-off across weighting schemes"
  )

print(p_trade_labeled)
save_plot(p_trade_labeled, "fig_sim_bias_stability_tradeoff_labeled.png", width = 13, height = 10)

# ------------------------------------------------------------
# Optional summary table
# ------------------------------------------------------------

write.csv(
  trade_sum2,
  file.path("aggregated", "bias_stability_tradeoff_summary.csv"),
  row.names = FALSE
)








weight_summary_tbl <- summarize_weight_diagnostics(
  wdat,
  group_vars = c("model", "sampling_design", "trend_scenario", "eps_range", "estimator")
)

write.csv(
  weight_summary_tbl,
  file.path("aggregated", "weight_diagnostics_summary.csv"),
  row.names = FALSE
)

# More compact table by estimator and model only
weight_summary_simple <- summarize_weight_diagnostics(
  wdat,
  group_vars = c("model", "estimator")
)

write.csv(
  weight_summary_simple,
  file.path("aggregated", "weight_diagnostics_summary_by_estimator.csv"),
  row.names = FALSE
)

