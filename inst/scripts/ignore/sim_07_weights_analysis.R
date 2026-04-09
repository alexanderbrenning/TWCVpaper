
source("../load_functions.R", chdir = TRUE, keep.source = TRUE)
source("../evaluation-functions/weights.R")

fig_dir <- "figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)



# ============================================================
# Weight diagnostics for one focal scenario
# strong trend, rho = 0.1
# Use only RF rows to avoid duplicates across models
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

wdat_raw <- readRDS(file.path("aggregated", "analysis_weight_diagnostics.rds"))
wdat_raw$model[wdat_raw$model == "ked"] <- "ked_het_x1"

# ------------------------------------------------------------
# Restrict to focal scenario and one model only
# ------------------------------------------------------------

wplot <- wdat_raw[
  wdat_raw$trend_scenario == "strong" &
    wdat_raw$eps_range == 0.1 &
    wdat_raw$model == "rf",
  ,
  drop = FALSE
]

if (nrow(wplot) == 0) {
  stop("No rows found for strong trend, rho = 0.1, model = rf.")
}

# ------------------------------------------------------------
# Keep only weighted estimators of interest
# ------------------------------------------------------------

estimators_keep <- c(
  "random_dwcv",
  "random_twcv",
  "random_twcv_fine",
  "random_twcv_extended",
  "random_twcv_extended_fine",
  "spatial_dwcv",
  "spatial_twcv",
  "spatial_twcv_fine",
  "spatial_twcv_extended",
  "spatial_twcv_extended_fine",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_twcv_fine",
  "buffered_twcv_extended",
  "buffered_twcv_extended_fine"
)

wplot <- wplot[wplot$estimator %in% estimators_keep, , drop = FALSE]

# ------------------------------------------------------------
# Labels
# ------------------------------------------------------------

wplot$sampling_design <- factor(
  wplot$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

estimator_labels <- c(
  random_dwcv = "Random DWCV",
  random_twcv = "Random TWCV",
  random_twcv_fine = "Random TWCV (fine)",
  random_twcv_extended = "Random TWCV (extended)",
  random_twcv_extended_fine = "Random TWCV (extended, fine)",
  
  spatial_dwcv = "Spatial DWCV",
  spatial_twcv = "Spatial TWCV",
  spatial_twcv_fine = "Spatial TWCV (fine)",
  spatial_twcv_extended = "Spatial TWCV (extended)",
  spatial_twcv_extended_fine = "Spatial TWCV (extended, fine)",
  
  buffered_dwcv = "Buffered DWCV",
  buffered_twcv = "Buffered TWCV",
  buffered_twcv_fine = "Buffered TWCV (fine)",
  buffered_twcv_extended = "Buffered TWCV (extended)",
  buffered_twcv_extended_fine = "Buffered TWCV (extended, fine)"
)

estimator_levels <- c(
  "random_dwcv",
  "random_twcv",
  "random_twcv_fine",
  "random_twcv_extended",
  "random_twcv_extended_fine",
  "spatial_dwcv",
  "spatial_twcv",
  "spatial_twcv_fine",
  "spatial_twcv_extended",
  "spatial_twcv_extended_fine",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_twcv_fine",
  "buffered_twcv_extended",
  "buffered_twcv_extended_fine"
)

wplot$estimator_lab <- factor(
  estimator_labels[wplot$estimator],
  levels = estimator_labels[estimator_levels]
)

# ------------------------------------------------------------
# Shared theme elements
# ------------------------------------------------------------

diag_theme <- theme_minimal() +
  theme(
    panel.spacing.x = unit(1.4, "lines"),
    panel.spacing.y = unit(1.0, "lines"),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 8)
  )

box_fill <- "grey85"

# ------------------------------------------------------------
# Figure 1: ESS fraction
# ------------------------------------------------------------

# LaTeX caption:
# \caption{
# Effective sample size (ESS) as a fraction of the number of weighted validation tasks for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
# Lower ESS fractions indicate stronger concentration of balancing weight on a small number of tasks and hence greater potential instability of the weighted estimator.
# Extended and fine TWCV variants generally produce smaller ESS fractions than standard TWCV, reflecting the increased difficulty of balancing richer task representations.
# }
# \label{fig:sim_ess_fraction_focal}

p_ess <- ggplot(wplot, aes(x = estimator_lab, y = ess_fraction)) +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip() +
  facet_grid(. ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "ESS / n",
    title = "Effective sample size fraction",
    subtitle = "Strong trend, \u03c1 = 0.1"
  )

print(p_ess)
save_plot(p_ess, "fig_sim_ess_fraction_strong_rho01.png", width = 11, height = 5.2)


# ------------------------------------------------------------
# Figure 2: Maximum weight
# ------------------------------------------------------------

# LaTeX caption:
# \caption{
# Distribution of maximum calibration weights for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
# Large maximum weights indicate that a small number of validation tasks dominate the weighted estimator.
# Extended and fine TWCV variants tend to produce more extreme weights than standard TWCV, particularly under clustered and preferential sampling.
# }
# \label{fig:sim_max_weight_focal}

p_maxw <- ggplot(wplot, aes(x = estimator_lab, y = max_weight)) +
  geom_hline(yintercept = 1, linewidth = 0.5) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip(ylim = c(0, 110)) +
  facet_grid(. ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "Maximum calibration weight",
    title = "Maximum balancing weight",
    subtitle = "Strong trend, \u03c1 = 0.1"
  )

print(p_maxw)
save_plot(p_maxw, "fig_sim_max_weight_strong_rho01.png", width = 11, height = 5.2)

# ------------------------------------------------------------
# Figure 3: 95th percentile weight
# ------------------------------------------------------------

# LaTeX caption:
# \caption{
# Distribution of the 95th percentile of calibration weights for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
# In contrast to the maximum weight, this summary is less sensitive to single extreme observations and therefore provides a more robust measure of weight concentration.
# Higher values indicate increasingly uneven weighting and reduced estimator stability.
# }
# \label{fig:sim_q95_weight_focal}

p_q95 <- ggplot(wplot, aes(x = estimator_lab, y = q95_weight)) +
  geom_hline(yintercept = 1, linewidth = 0.5) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip() +
  facet_grid(. ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "95th percentile weight",
    title = "Upper-tail balancing weight concentration",
    subtitle = "Strong trend, \u03c1 = 0.1"
  )

print(p_q95)
save_plot(p_q95, "fig_sim_q95_weight_strong_rho01.png", width = 11, height = 5.2)

# ------------------------------------------------------------
# Figure 4: Gini coefficient
# ------------------------------------------------------------

# LaTeX caption:
# \caption{
# Gini coefficients of balancing weights for the focal simulation scenario with strong trend and residual correlation range $\rho = 0.1$.
# Higher values indicate stronger inequality in the weight distribution and therefore less stable weighted estimators.
# The figure summarizes how concentration of balancing weights increases with balancing dimensionality and finer discretization.
# }
# \label{fig:sim_weight_gini_focal}

p_gini <- ggplot(wplot, aes(x = estimator_lab, y = gini)) +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  geom_boxplot(outlier.shape = NA, width = 0.7, fill = box_fill) +
  coord_flip() +
  facet_grid(. ~ sampling_design) +
  diag_theme +
  labs(
    x = NULL,
    y = "Gini coefficient",
    title = "Concentration of balancing weights",
    subtitle = "Strong trend, \u03c1 = 0.1"
  )

print(p_gini)
save_plot(p_gini, "fig_sim_weight_gini_strong_rho01.png", width = 11, height = 5.2)

# ------------------------------------------------------------
# Optional summary table
# ------------------------------------------------------------

weight_summary_focal <- summarize_weight_diagnostics(
  wplot,
  group_vars = c("sampling_design", "estimator")
)

write.csv(
  weight_summary_focal,
  file.path("aggregated", "weight_diagnostics_strong_rho01.csv"),
  row.names = FALSE
)
