# -------------------------------------------------------------------------
# NO2 case study: plotting selected estimator results and task distributions
#
# Purpose:
#   Generate manuscript figures for the NO2 case study, including:
#     1) estimated deployment RMSE by estimator and model
#     2) empirical task distributions in (population count, d) space
#
# Inputs:
#   - no2_results/res_no2.rds
#   - no2_results/no2_data.rds
#   - no2_summary/no2_results_flat.rds
#   - no2_summary/no2_results_long.rds
#
# Outputs:
#   - Figure files written to `no2_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file names are kept fixed because they are already used in the
#     manuscript.
#   - Estimator selection and display labels are controlled in `estimator_spec`.
# -------------------------------------------------------------------------

devtools::load_all()

library(dplyr)
library(ggplot2)
library(grid)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "no2_results"
summary_dir <- "no2_summary"
fig_dir <- "no2_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Load saved objects
# -------------------------------------------------------------------------

dat_no2 <- readRDS(file.path(results_dir, "no2_data.rds"))
res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))

agg <- list(
  flat = readRDS(file.path(summary_dir, "no2_results_flat.rds")),
  long = readRDS(file.path(summary_dir, "no2_results_long.rds"))
)

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

keep_models <- c("rf", "ked")

keep_designs <- c(
  "model_based",
  "loocv",
  "cv_random",
  "cv_spatial",
  "cv_knndm_geo",
  "cv_knndm_feature",
  "buffered_loo"
)

design_labels <- c(
  model_based = "Model-based",
  loocv = "LOOCV",
  cv_random = "Random CV",
  cv_spatial = "LOBO CV",
  cv_knndm_geo = "Spatial kNNDM",
  cv_knndm_feature = "Feature-kNNDM",
  buffered_loo = "Target-buffered LOO"
)

# Estimator specification:
# - estimator_id: internal identifier used after combining design + estimator
# - label: plot label
# - keep: whether this estimator is currently shown
#
# Full comparison retains every originally listed variant; the main plot
# uses the principal subset below.
estimator_spec <- data.frame(
  estimator_id = c(
    "model_based",
    "loocv",
    "random_unweighted",
    "random_iwcv",
    "random_twcv",
    "spatial_unweighted",
    "knndm_geo_unweighted",
    "knndm_feature_unweighted",
    "buffered_iwcv",
    "buffered_dwcv",
    "buffered_twcv"
  ),
  label = c(
    "Model-based",
    "LOOCV",
    "Unweighted random CV",
    "IW random CV",
    "TW random CV",
    "Unweighted LOBOCV",
    "Unweighted spatial kNNDM CV",
    "Unweighted feature kNNDM CV",
    "IW target-buffered LOO CV",
    "DW target-buffered LOO CV",
    "TW target-buffered LOO CV"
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
estimator_spec$order <- match(
  estimator_spec$estimator_id,
  c(setdiff(estimator_spec$estimator_id, principal_ids), rev(principal_ids))
)
estimator_spec$keep <- TRUE

keep_estimator_ids <- estimator_spec$estimator_id[order(estimator_spec$order)]
keep_estimator_ids <- keep_estimator_ids[keep_estimator_ids %in% estimator_spec$estimator_id[estimator_spec$keep]]

# -------------------------------------------------------------------------
# Small helpers
# -------------------------------------------------------------------------

make_estimator_id <- function(design, estimator) {
  dplyr::case_when(
    design == "model_based" ~ "model_based",
    design == "loocv" ~ "loocv",
    design == "cv_random" ~ paste0("random_", estimator),
    design == "cv_spatial" ~ paste0("spatial_", estimator),
    design == "cv_knndm_geo" ~ paste0("knndm_geo_", estimator),
    design == "cv_knndm_feature" ~ paste0("knndm_feature_", estimator),
    design == "buffered_loo" ~ paste0("buffered_", estimator),
    TRUE ~ paste0(design, "_", estimator)
  )
}

recode_model <- function(x) {
  factor(
    x,
    levels = c("rf", "ked"),
    labels = c("Random forest", "Regression-kriging")
  )
}

recode_design <- function(x, keep_designs) {
  factor(
    x,
    levels = keep_designs,
    labels = unname(design_labels[keep_designs])
  )
}

extract_distance_discrepancy_table <- function(res_no2) {
  out <- lapply(names(res_no2$results), function(m) {
    tab <- res_no2$results[[m]]$distance_discrepancy_table
    if (is.null(tab) || !nrow(tab)) return(NULL)
    tab$model <- m
    tab
  })

  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) return(NULL)

  do.call(rbind, out)
}

# -------------------------------------------------------------------------
# Prepare estimator table
# -------------------------------------------------------------------------

stopifnot(is.list(agg))
stopifnot(all(c("flat", "long") %in% names(agg)))

est_long <- agg$long
dist_tbl <- extract_distance_discrepancy_table(res_no2)

plot_dat <- est_long %>%
  dplyr::filter(model %in% keep_models) %>%
  dplyr::mutate(
    estimator_id = make_estimator_id(design, estimator)
  ) %>%
  dplyr::filter(estimator_id %in% keep_estimator_ids) %>%
  dplyr::mutate(
    model = recode_model(model),
    estimator_lab = factor(
      estimator_spec$label[match(estimator_id, estimator_spec$estimator_id)],
      levels = estimator_spec$label[match(keep_estimator_ids, estimator_spec$estimator_id)]
    )
  ) %>%
  droplevels()

# -------------------------------------------------------------------------
# Figure 1:
# Estimated RMSE by estimator, with model shown by color and symbol
# -------------------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=0.9\textwidth]{fig_no2_rmse_by_estimator.png}
# \caption{
# Estimated deployment RMSE in the NO$_2$ case study for selected validation
# estimators. Symbols and colors distinguish the random forest and
# regression-kriging models. The full supplementary version additionally
# includes model-based estimates and ordinary LOOCV.
# }
# \label{fig:no2_rmse_by_estimator}
# \end{figure}

p_rmse <- ggplot(
  plot_dat %>% dplyr::filter(metric == "rmse"),
  aes(x = estimator_lab, y = value, shape = model, color = model)
) +
  geom_point(size = 3, na.rm = TRUE) +
  coord_flip() +
  scale_y_continuous(
    limits = c(0, NA),
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_shape_manual(
    values = c(
      "Random forest" = 17,
      "Regression-kriging" = 18
    )
  ) +
  scale_color_manual(
    values = c(
      "Random forest" = "darkgreen",
      "Regression-kriging" = "darkmagenta"
    )
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 8)
  ) +
  labs(
    x = NULL,
    y = "Estimated RMSE",
    shape = "Model",
    color = "Model"
  )

save_plot(p_rmse, "aqsfig_full_rmse.png", width = 7, height = 3.5, fig_dir = fig_dir)
p_rmse_main <- p_rmse %+% dplyr::filter(plot_dat, metric == "rmse", estimator_id %in% principal_ids)
print(p_rmse_main)
save_plot(p_rmse_main, "aqfig3.png", width = 7, height = 3, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Figure 2:
# Joint task distribution in (population count, d) space
# -------------------------------------------------------------------------

extract_task_distribution_no2 <- function(res,
                                          n_grid = 5000,
                                          n_loocv = 2000,
                                          n_random = 2000,
                                          n_spatial = 2000,
                                          n_buffered = 10000,
                                          n_knndm = 2000) {
  out <- list()
  k <- 1L

  add_tasks <- function(df, task_type, n_sample) {
    if (is.null(df) || nrow(df) == 0) return(NULL)

    keep <- seq_len(nrow(df))
    if (!is.null(n_sample) && nrow(df) > n_sample) {
      keep <- sample(keep, size = n_sample)
    }

    tmp <- df[keep, c("pop_dens_local", "d"), drop = FALSE]
    tmp$task_type <- task_type
    tmp
  }

  if (!is.null(res$tasks$grid_tasks)) {
    out[[k]] <- add_tasks(res$tasks$grid_tasks, "Deployment", n_grid); k <- k + 1L
  }
  if (!is.null(res$loocv$losses)) {
    out[[k]] <- add_tasks(res$loocv$losses, "LOO", n_loocv); k <- k + 1L
  }
  if (!is.null(res$cv_random$losses)) {
    out[[k]] <- add_tasks(res$cv_random$losses, "Random", n_random); k <- k + 1L
  }
  if (!is.null(res$cv_spatial$losses)) {
    out[[k]] <- add_tasks(res$cv_spatial$losses, "LOBO", n_spatial); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_geo$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_geo$losses, "Geo kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$cv_knndm_feature$losses)) {
    out[[k]] <- add_tasks(res$cv_knndm_feature$losses, "Feature kNNDM", n_knndm); k <- k + 1L
  }
  if (!is.null(res$buffered_loo$results$losses)) {
    out[[k]] <- add_tasks(res$buffered_loo$results$losses, "Target-buffered LOO", n_buffered); k <- k + 1L
  }

  out <- out[!vapply(out, is.null, logical(1))]
  if (!length(out)) return(NULL)

  task_df <- do.call(rbind, out)
  rownames(task_df) <- NULL
  task_df
}

task_df <- extract_task_distribution_no2(res_no2$results$rf)

task_df$task_type[task_df$task_type == "Geo kNNDM"] <- "Spatial kNNDM"

task_df$task_type <- factor(
  task_df$task_type,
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

task_df$log_pop_dens_local <- log1p(task_df$pop_dens_local)

nx <- 30
nd <- 30

x_breaks <- seq(
  min(task_df$log_pop_dens_local, na.rm = TRUE),
  max(task_df$log_pop_dens_local, na.rm = TRUE),
  length.out = nx + 1
)

d_max <- stats::quantile(task_df$d, 0.995, na.rm = TRUE)
d_breaks <- seq(0, d_max, length.out = nd + 1)

task_df <- task_df %>%
  dplyr::filter(
    is.finite(log_pop_dens_local),
    is.finite(d),
    d >= 0,
    d <= d_max
  ) %>%
  dplyr::mutate(
    x_bin = cut(log_pop_dens_local, breaks = x_breaks, include.lowest = TRUE, labels = FALSE),
    d_bin = cut(d, breaks = d_breaks, include.lowest = TRUE, labels = FALSE)
  ) %>%
  dplyr::filter(!is.na(x_bin), !is.na(d_bin))

freq_df <- task_df %>%
  dplyr::group_by(task_type, x_bin, d_bin) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::group_by(task_type) %>%
  dplyr::mutate(freq = n / sum(n)) %>%
  dplyr::ungroup()

x_mids <- (x_breaks[-1] + x_breaks[-length(x_breaks)]) / 2
d_mids <- (d_breaks[-1] + d_breaks[-length(d_breaks)]) / 2

freq_df$x_mid <- x_mids[freq_df$x_bin]
freq_df$d_mid <- d_mids[freq_df$d_bin]

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_no2_popd_d_empirical_frequency.png}
# \caption{
# Joint task distribution in the space of population count and
# prediction distance in the NO$_2$ case study. Relative frequencies are shown
# separately for the deployment target and for the task distributions induced
# by the different validation designs. This figure visualizes where validation
# tasks under- or over-represent the deployment domain in descriptor space.
# }
# \label{fig:no2_popd_d_empirical_frequency}
# \end{figure}

p_popd_d <- ggplot(freq_df, aes(x = x_mid, y = d_mid, fill = freq)) +
  geom_tile() +
  scale_fill_viridis_c(
    name = "Relative\nfrequency",
    trans = "sqrt"
  ) +
  facet_wrap(~ task_type, ncol = 4) +
  scale_y_continuous(labels = function(x) x / 1000) +
  theme_bw() +
  labs(
    x = "log(1 + population count)",
    y = "Prediction distance (km)"
  )

message("Task-distribution facet labels: ",
        paste(levels(droplevels(freq_df$task_type)), collapse = ", "))
save_plot(p_popd_d, "aqsfig_full_tasks.png", width = 12, height = 5, fig_dir = fig_dir)
p_popd_d_main <- (p_popd_d %+% dplyr::filter(freq_df, task_type != "LOO")) +
  facet_wrap(~ task_type, ncol = 3)
print(p_popd_d_main)
save_plot(p_popd_d_main, "aqfig2.png", width = 9, height = 5, fig_dir = fig_dir)

message("Task-distribution figures saved to: ",
        normalizePath(file.path(fig_dir, "aqfig2.png"), winslash = "/"),
        "\n",
        normalizePath(file.path(fig_dir, "aqsfig_full_tasks.png"), winslash = "/"))
