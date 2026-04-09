# ============================================================
# Plot virtual-species simulation results
# ============================================================

source("../load_functions.R", chdir = TRUE, keep.source = TRUE)
source("../evaluation-functions/weights.R", chdir = TRUE, keep.source = TRUE)
source("code/sim_utils.R")
source("../virtual_species-functions/virtual_species.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

# ------------------------------------------------------------
# User settings
# ------------------------------------------------------------

results_dir <- "results"
fig_dir <- file.path(results_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Example filters; set to NULL to keep all
filter_model <- NULL             # e.g. "rf" or "lm"
filter_sampling_design <- NULL   # e.g. c("random", "clustered", "biased")

# ------------------------------------------------------------
# Small helpers
# ------------------------------------------------------------


extract_named_scalar <- function(x, nm) {
  if (is.null(x)) return(NA_real_)
  if (length(x) == 0) return(NA_real_)
  if (!is.null(names(x)) && nm %in% names(x)) return(unname(x[[nm]]))
  NA_real_
}

subset_results <- function(x,
                           model = NULL,
                           sampling_design = NULL) {
  out <- x

  if (!is.null(model)) {
    out <- out[out$model %in% model, , drop = FALSE]
  }
  if (!is.null(sampling_design)) {
    out <- out[out$sampling_design %in% sampling_design, , drop = FALSE]
  }

  out
}

summarize_rmse_error <- function(x,
                                 group_vars = c("model", "sampling_design", "estimator")) {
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
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}

add_separator_rows <- function(dat,
                               estimator_levels,
                               sep_levels = c("sep1", "sep2", "sep3", "sep4", "sep5")) {
  facet_combos <- unique(dat[, c("model", "sampling_design")])

  sep_rows <- do.call(rbind, lapply(seq_len(nrow(facet_combos)), function(i) {
    do.call(rbind, lapply(sep_levels, function(sep) {
      data.frame(
        model = facet_combos$model[i],
        sampling_design = facet_combos$sampling_design[i],
        estimator = sep,
        rmse_error = NA_real_,
        mse_error = NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  }))

  out <- rbind(
    dat[, c("model", "sampling_design", "estimator", "rmse_error", "mse_error")],
    sep_rows
  )

  out$estimator <- factor(out$estimator, levels = estimator_levels)
  out
}

extract_model_based_mse <- function(x) {
  if (is.null(x)) return(NA_real_)

  if (is.atomic(x) && length(x) == 1) {
    return(as.numeric(x))
  }

  if (!is.null(names(x)) && "mse" %in% names(x)) {
    return(as.numeric(x[["mse"]]))
  }

  if (!is.null(names(x)) && "rmse" %in% names(x)) {
    return(as.numeric(x[["rmse"]])^2)
  }

  NA_real_
}

# ------------------------------------------------------------
# Build plotting table from saved result objects
# ------------------------------------------------------------

files <- list.files(results_dir, pattern = "^vsim_iter_.*\\.rds$", full.names = TRUE)
if (length(files) == 0) {
  stop("No result files found in '", results_dir, "'.", call. = FALSE)
}


make_estimator_prefix <- function(scheme) {
  switch(
    scheme,
    loocv = "",
    cv_random = "random",
    cv_spatial = "spatial",
    cv_knndm_geo = "knndm_geo",
    cv_knndm_feature = "knndm_feature",
    buffered_loo = "buffered",
    stop("Unknown scheme: ", scheme, call. = FALSE)
  )
}

make_estimator_name <- function(scheme, est_name) {
  if (scheme == "loocv") {
    return("loocv")
  }

  prefix <- make_estimator_prefix(scheme)

  suffix <- switch(
    est_name,
    unweighted = "unweighted",
    dwcv = "dwcv",
    twcv_extended = "twcv",
    iwcv = "iwcv",
    est_name
  )

  paste(prefix, suffix, sep = "_")
}


res_list <- lapply(files, readRDS)

rows <- list()
kk <- 0L

for (obj in res_list) {
  iter_id <- obj$iter_id %||% NA_integer_

  for (design in names(obj$results)) {
    for (model in names(obj$results[[design]])) {
      rr <- obj$results[[design]][[model]]

      dep_perf <- rr$deployment$performance %||% NULL
      deployment_mse <- rr$deployment$deployment_risk %||% extract_named_scalar(dep_perf, "mse")
      deployment_rmse <- sqrt(deployment_mse)

      # ------------------------
      # model-based estimator
      # ------------------------
      mb_mse <- extract_model_based_mse(rr$deployment$model_based)
      mb_rmse <- if (is.finite(mb_mse)) sqrt(mb_mse) else NA_real_

      kk <- kk + 1L
      rows[[kk]] <- data.frame(
        iter_id = iter_id,
        model = model,
        sampling_design = design,
        estimator = "model_based",
        estimate_mse = mb_mse,
        deployment_mse = deployment_mse,
        estimate_rmse = mb_rmse,
        deployment_rmse = deployment_rmse,
        stringsAsFactors = FALSE
      )

      # ------------------------
      # CV-like estimator blocks
      # ------------------------
      scheme_map <- list(
        loocv = rr$loocv,
        cv_random = rr$cv_random,
        cv_spatial = rr$cv_spatial,
        cv_knndm_geo = rr$cv_knndm_geo,
        cv_knndm_feature = rr$cv_knndm_feature,
        buffered_loo = rr$buffered_loo
      )

      for (scheme in names(scheme_map)) {
        block <- scheme_map[[scheme]]
        if (is.null(block) || is.null(block$estimators)) next

        ests <- block$estimators

        for (est_name in names(ests)) {
          # keep only the estimators you actually want to plot
          if (scheme == "loocv" && est_name != "unweighted") next
          if (!(est_name %in% c("unweighted", "dwcv", "twcv_extended", "iwcv"))) next

          est <- ests[[est_name]]

          kk <- kk + 1L
          rows[[kk]] <- data.frame(
            iter_id = iter_id,
            model = model,
            sampling_design = design,
            estimator = make_estimator_name(scheme, est_name),
            estimate_mse = extract_named_scalar(est, "mse"),
            deployment_mse = deployment_mse,
            estimate_rmse = sqrt(extract_named_scalar(est, "mse")),
            deployment_rmse = deployment_rmse,
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

dat <- bind_rows(rows)

if (nrow(dat) == 0) {
  stop("No rows created from result files.", call. = FALSE)
}

# ------------------------------------------------------------
# Derived error measures
# ------------------------------------------------------------

dat$rmse_error <- dat$estimate_rmse - dat$deployment_rmse
dat$mse_error  <- dat$estimate_mse  - dat$deployment_mse

# ------------------------------------------------------------
# Apply filters
# ------------------------------------------------------------

dat <- subset_results(
  dat,
  model = filter_model,
  sampling_design = filter_sampling_design
)

if (nrow(dat) == 0) {
  stop("No rows left after filtering.", call. = FALSE)
}

# ------------------------------------------------------------
# Factor levels and labels
# ------------------------------------------------------------

estimators_of_interest <- c(
  "model_based",
  "loocv",
  "random_unweighted",
  "random_dwcv",
  "random_twcv",
  "random_iwcv",
  "spatial_unweighted",
  "spatial_dwcv",
  "spatial_twcv",
  "spatial_iwcv",
  "knndm_geo_unweighted",
  "knndm_geo_dwcv",
  "knndm_geo_twcv",
  "knndm_geo_iwcv",
  "knndm_feature_unweighted",
  "knndm_feature_dwcv",
  "knndm_feature_twcv",
  "knndm_feature_iwcv",
  "buffered_unweighted",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_iwcv"
)

estimator_levels <- c(
  "model_based",
  "loocv",
  "sep1",
  "random_unweighted",
  "random_dwcv",
  "random_twcv",
  "random_iwcv",
  "sep2",
  "spatial_unweighted",
  "spatial_dwcv",
  "spatial_twcv",
  "spatial_iwcv",
  "sep3",
  "knndm_geo_unweighted",
  "knndm_geo_dwcv",
  "knndm_geo_twcv",
  "knndm_geo_iwcv",
  "sep4",
  "knndm_feature_unweighted",
  "knndm_feature_dwcv",
  "knndm_feature_twcv",
  "knndm_feature_iwcv",
  "sep5",
  "buffered_unweighted",
  "buffered_dwcv",
  "buffered_twcv",
  "buffered_iwcv"
)


estimator_labels <- c(
  model_based = "Model-based",
  loocv = "LOOCV",

  sep1 = " ",   # random
  random_unweighted = "Random CV",
  random_dwcv = "Random DWCV",
  random_twcv = "Random TWCV",
  random_iwcv = "Random IWCV",

  sep2 = "  ",  # spatial
  spatial_unweighted = "Spatial CV",
  spatial_dwcv = "Spatial DWCV",
  spatial_twcv = "Spatial TWCV",
  spatial_iwcv = "Spatial IWCV",

  sep3 = "   ", # kNNDM (geographic)
  knndm_geo_unweighted = "kNNDM (geo)",
  knndm_geo_dwcv = "kNNDM (geo, DWCV)",
  knndm_geo_twcv = "kNNDM (geo, TWCV)",
  knndm_geo_iwcv = "kNNDM (geo, IWCV)",

  sep4 = "    ", # kNNDM (feature)
  knndm_feature_unweighted = "kNNDM (feature)",
  knndm_feature_dwcv = "kNNDM (feature, DWCV)",
  knndm_feature_twcv = "kNNDM (feature, TWCV)",
  knndm_feature_iwcv = "kNNDM (feature, IWCV)",

  sep5 = "     ", # buffered
  buffered_unweighted = "Buffered CV",
  buffered_dwcv = "Buffered DWCV",
  buffered_twcv = "Buffered TWCV",
  buffered_iwcv = "Buffered IWCV"
)

dat <- dat[dat$estimator %in% estimators_of_interest, , drop = FALSE]

dat$estimator <- factor(dat$estimator, levels = estimator_levels)

dat$model <- factor(
  dat$model,
  levels = c("rf","lm"),
  labels = c("Random forest","Linear model")
)

dat$sampling_design <- factor(
  dat$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

dat$estimator_lab <- factor(
  estimator_labels[as.character(dat$estimator)],
  levels = estimator_labels[estimator_levels]
)

# ------------------------------------------------------------
# Summary tables
# ------------------------------------------------------------

summary_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)
write.csv(summary_tbl,
          file.path(results_dir, "rmse_error_summary.csv"),
          row.names = FALSE)

summary_estimator <- summarize_rmse_error(
  dat,
  group_vars = c("model", "estimator")
)
write.csv(summary_estimator,
          file.path(results_dir, "rmse_error_summary_by_estimator.csv"),
          row.names = FALSE)

mean_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

mean_tbl$estimator <- factor(mean_tbl$estimator, levels = estimator_levels)
mean_tbl$estimator_lab <- factor(
  estimator_labels[as.character(mean_tbl$estimator)],
  levels = estimator_labels[estimator_levels]
)

write.csv(mean_tbl,
          file.path(results_dir, "rmse_error_mean_table.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# Plot 1: RMSE estimator error boxplot
# ------------------------------------------------------------

p1_dat <- add_separator_rows(
  dat,
  estimator_levels = estimator_levels,
  sep_levels = c("sep1", "sep2", "sep3", "sep4", "sep5")
)

p1_dat$model <- factor(
  p1_dat$model,
  levels = levels(dat$model)
)
p1_dat$sampling_design <- factor(
  p1_dat$sampling_design,
  levels = levels(dat$sampling_design)
)
p1_dat$estimator_lab <- factor(
  estimator_labels[as.character(p1_dat$estimator)],
  levels = estimator_labels[estimator_levels]
)


# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_rmse_error_boxplot.png}
# \caption{
#   Distribution of RMSE estimator error across simulation runs.
#   The RMSE estimator error is defined as the difference between the estimated RMSE and the true deployment RMSE.
#   Results are shown for different validation schemes and weighting strategies, grouped by sampling design (columns) and model type (rows).
#   Horizontal dashed lines indicate zero error.
#   Boxplots summarize the distribution across simulation iterations.
# }
# \label{fig:rmse_error_boxplot_vs}
# \end{figure}
p1 <- ggplot(p1_dat, aes(x = estimator_lab, y = rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.7,
    na.rm = TRUE,
    fill = "grey85",
    color = "black"
  ) +
  coord_flip(ylim = c(-0.20, 0.20)) +
  facet_grid(model ~ sampling_design, drop = FALSE) +
  theme_minimal() +
  theme(
    panel.spacing.x = unit(0.6, "lines"),
    panel.spacing.y = unit(1.0, "lines")
  ) +
  labs(
    x = NULL,
    y = "RMSE estimator error",
    title = "RMSE estimator error by validation design"
  )

print(p1)
save_plot(p1, "fig_rmse_error_boxplot.png", width = 10, height = 6)

# ------------------------------------------------------------
# Plot 2: Mean RMSE estimator error with CI
# ------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_mean_rmse_error.png}
# \caption{
#   Mean RMSE estimator error across simulation runs with 95\% confidence intervals.
#   Points indicate the mean error, and vertical bars denote approximate normal-based confidence intervals across simulation iterations.
#   Panels are arranged by sampling design (columns) and model type (rows).
#   Horizontal dashed lines indicate zero error.
# }
# \label{fig:mean_rmse_error_vs}
# \end{figure}
p2 <- ggplot(mean_tbl, aes(x = estimator_lab, y = mean_rmse_error)) +
  geom_hline(yintercept = 0, linetype = 2) +
  geom_point(na.rm = TRUE) +
  geom_errorbar(
    aes(
      ymin = mean_rmse_error - 1.96 * sd_rmse_error / sqrt(n),
      ymax = mean_rmse_error + 1.96 * sd_rmse_error / sqrt(n)
    ),
    width = 0,
    na.rm = TRUE
  ) +
  coord_flip(ylim = c(-0.12, 0.12)) +
  facet_grid(model ~ sampling_design, drop = FALSE) +
  theme_minimal() +
  theme(
    panel.spacing.x = unit(0.6, "lines"),  # gap between sampling designs
    panel.spacing.y = unit(1.0, "lines")   # gap between models (optional)
  ) +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error",
    title = "Mean RMSE estimator error across simulations"
  )

print(p2)
save_plot(p2, "fig_mean_rmse_error.png", width = 10, height = 6)

# ------------------------------------------------------------
# Plot 3: Standard deviation of RMSE estimator error
# ------------------------------------------------------------

# LaTeX figure:
# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sd_rmse_error.png}
# \caption{
# Standard deviation of RMSE estimator error across simulation runs in the virtual-species study.
# The RMSE estimator error is defined as the difference between the estimated RMSE and the true deployment RMSE.
# Higher values indicate greater variability of the estimator across simulation replicates.
# Results are shown by sampling design (columns) and model type (rows).
# }
# \label{fig:sd_rmse_error_vs}
# \end{figure}

p3 <- ggplot(mean_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_point(na.rm = TRUE) +
  coord_flip(ylim = c(0, 0.1)) +
  facet_grid(model ~ sampling_design, drop = FALSE) +
  theme_minimal() +
  theme(
    panel.spacing.x = unit(0.6, "lines"),
    panel.spacing.y = unit(1.0, "lines")
  ) +
  labs(
    x = NULL,
    y = "Standard deviation of RMSE estimator error",
    title = "Variability of RMSE estimator error across simulations"
  )

print(p3)
save_plot(p3, "fig_sd_rmse_error.png", width = 10, height = 6)

