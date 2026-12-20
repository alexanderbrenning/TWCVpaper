# -------------------------------------------------------------------------
# Virtual-species simulation study: plot estimator performance summaries
#
# Purpose:
#   Read raw virtual-species simulation results, construct estimator-error
#   tables, summarise RMSE-estimation performance, and generate manuscript
#   figures used in the paper and supplementary material.
#
# Inputs:
#   - Raw iteration-level result files in `vs_results/`
#
# Outputs:
#   - Summary tables written to `vs_summary/`
#   - Figure files written to `vs_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file names are kept fixed because they are already used in the
#     manuscript.
#   - Estimator selection, ordering, and labels are controlled explicitly in
#     `estimator_spec` below.
# -------------------------------------------------------------------------

devtools::load_all()

library(dplyr)
library(ggplot2)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "vs_results"
summary_dir <- "vs_summary"
fig_dir <- "vs_figures"

dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

# Optional filters; set to NULL to keep all
filter_model <- NULL
filter_sampling_design <- NULL

# Estimator specification for plotting:
# - order  : plotting order
# - label  : display label
#
# Full supplementary comparisons use all listed estimators.
# The principal figure uses the subset below; only saved estimates are plotted.
estimator_spec <- data.frame(
  estimator = c(
    "model_based",
    "loocv",
    "random_unweighted",
    "random_iwcv",
    "random_twcv",
    "spatial_unweighted",
    "knndm_geo_unweighted",
    "knndm_geo_twcv",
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
    "TW spatial kNNDM CV",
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
comparison_ids <- c(append(principal_ids, "knndm_geo_twcv", after = 2L), "loocv", "model_based")
estimator_spec$order <- match(estimator_spec$estimator, rev(comparison_ids))

# -------------------------------------------------------------------------
# Small helpers
# -------------------------------------------------------------------------

extract_named_scalar <- function(x, nm) {
  if (is.null(x)) return(NA_real_)
  if (length(x) == 0) return(NA_real_)
  if (!is.null(names(x)) && nm %in% names(x)) return(unname(x[[nm]]))
  NA_real_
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
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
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
    iwcv = "iwcv",
    dwcv = "dwcv",
    twcv_extended = "twcv",
    est_name
  )

  paste(prefix, suffix, sep = "_")
}

# -------------------------------------------------------------------------
# Read raw result files
# -------------------------------------------------------------------------

files <- list.files(results_dir, pattern = "^vsim_iter_.*\\.rds$", full.names = TRUE)
if (length(files) == 0) {
  stop("No result files found in '", results_dir, "'.", call. = FALSE)
}

res_list <- lapply(files, function(f) {
  obj <- readRDS(f)
  # The figures need estimator summaries, weights and case IDs only.
  obj$diagnostics <- NULL
  for (design in names(obj$results)) {
    for (model in names(obj$results[[design]])) {
      rr <- obj$results[[design]][[model]]
      rr$tasks <- NULL
      for (nm in c("loocv", "cv_random", "cv_spatial", "cv_knndm_geo",
                   "cv_knndm_feature", "buffered_loo")) {
        if (!is.null(rr[[nm]])) {
          rr[[nm]]$losses <- NULL
          rr[[nm]]$folds <- NULL
          rr[[nm]]$task_object <- NULL
        }
      }
      obj$results[[design]][[model]] <- rr
    }
  }
  obj
})

# -------------------------------------------------------------------------
# Build plotting table from saved result objects
# -------------------------------------------------------------------------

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

      # Model-based deployment-risk estimate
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

      # CV-like estimator blocks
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
          # Keep only estimator families that are intended for plotting
          if (scheme == "loocv" && est_name != "unweighted") next
          if (!(est_name %in% c("unweighted", "iwcv", "dwcv", "twcv_extended"))) next

          est <- ests[[est_name]]
          estimator_name <- make_estimator_name(scheme, est_name)

          kk <- kk + 1L
          rows[[kk]] <- data.frame(
            iter_id = iter_id,
            model = model,
            sampling_design = design,
            estimator = estimator_name,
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

dat <- dplyr::bind_rows(rows)

if (nrow(dat) == 0) {
  stop("No rows created from result files.", call. = FALSE)
}

# -------------------------------------------------------------------------
# Derived error measures
# -------------------------------------------------------------------------

dat$rmse_error <- dat$estimate_rmse - dat$deployment_rmse
dat$mse_error  <- dat$estimate_mse  - dat$deployment_mse

# -------------------------------------------------------------------------
# Apply optional filters
# -------------------------------------------------------------------------

dat <- subset_results(
  dat,
  model = filter_model,
  sampling_design = filter_sampling_design
)

if (nrow(dat) == 0) {
  stop("No rows left after filtering.", call. = FALSE)
}

# -------------------------------------------------------------------------
# Apply estimator specification
# -------------------------------------------------------------------------

# The virtual-species analysis stores target weighting as twcv_extended,
# which make_estimator_name() maps to random_twcv for random resampling.
# Older saved runs may not contain this estimate; do not refit models here.
random_twcv_valid <- dat$estimator == "random_twcv" &
  is.finite(dat$rmse_error)
if (any(random_twcv_valid)) {
  message("TW random CV: ", sum(random_twcv_valid),
          " finite replicate-level estimates found.")
} else {
  warning("No finite TW random CV estimates in the selected saved results; ",
          "this estimator will not be shown.", call. = FALSE)
  dat <- dat[dat$estimator != "random_twcv", , drop = FALSE]
}

tw_knndm_valid <- dat$estimator == "knndm_geo_twcv" & is.finite(dat$rmse_error)
message("TW spatial kNNDM CV: ", sum(tw_knndm_valid), " finite replicate-level estimates found.")
if (!any(tw_knndm_valid)) {
  warning("No finite TW spatial kNNDM CV estimates in saved results; omitting estimator.", call. = FALSE)
  dat <- dat[dat$estimator != "knndm_geo_twcv", , drop = FALSE]
}

dat <- dat %>%
  dplyr::filter(estimator %in% estimator_spec$estimator) %>%
  dplyr::left_join(estimator_spec, by = "estimator")

if (nrow(dat) == 0) {
  stop("No rows left after applying estimator specification.", call. = FALSE)
}

dat$estimator <- factor(
  dat$estimator,
  levels = estimator_spec$estimator[order(estimator_spec$order)]
)

dat$model <- factor(
  dat$model,
  levels = c("rf", "lm"),
  labels = c("Random forest", "Linear model")
)

dat$sampling_design <- factor(
  dat$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

dat$estimator_lab <- factor(
  dat$label,
  levels = estimator_spec$label[order(estimator_spec$order)]
)

# -------------------------------------------------------------------------
# Summary tables
# -------------------------------------------------------------------------

summary_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

write.csv(
  summary_tbl,
  file.path(summary_dir, "rmse_error_summary.csv"),
  row.names = FALSE
)

summary_estimator <- summarize_rmse_error(
  dat,
  group_vars = c("model", "estimator")
)

mean_tbl <- summarize_rmse_error(
  dat,
  group_vars = c("model", "sampling_design", "estimator")
)

mean_tbl <- mean_tbl %>%
  dplyr::left_join(estimator_spec, by = "estimator")

mean_tbl$estimator <- factor(
  mean_tbl$estimator,
  levels = estimator_spec$estimator[order(estimator_spec$order)]
)

mean_tbl$estimator_lab <- factor(
  mean_tbl$label,
  levels = estimator_spec$label[order(estimator_spec$order)]
)

# -------------------------------------------------------------------------
# Plot 1: Mean RMSE estimator error with confidence intervals
# -------------------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_mean_rmse_error.png}
# \caption{
#   Mean RMSE estimator error across simulation runs with 95\% confidence
#   intervals. Points indicate the mean error, and vertical bars denote
#   approximate normal-based confidence intervals across simulation
#   iterations. Panels are arranged by sampling design (columns) and model
#   type (rows). Horizontal dashed lines indicate zero error.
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
  coord_flip() +
  facet_grid(model ~ sampling_design, drop = FALSE) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Mean RMSE estimator error"
  )

print(p2)
save_plot(p2, "vsfig2.png", width = 9, height = 4.5, fig_dir = fig_dir)

# Main-text comparison; retain full figures under their existing filenames.
principal_tbl <- dplyr::filter(mean_tbl, estimator %in% principal_ids)
if (nrow(principal_tbl) == 0) {
  stop("No principal estimator rows found.", call. = FALSE)
}
p2_main <- (p2 %+% principal_tbl) +
  coord_flip(ylim = c(-0.12, 0.12))
print(p2_main)
save_plot(p2_main, "vfig1.png", width = 9, height = 4, fig_dir = fig_dir)

# -------------------------------------------------------------------------
# Plot 2: Standard deviation of RMSE estimator error
# -------------------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sd_rmse_error.png}
# \caption{
#   Standard deviation of RMSE estimator error across simulation runs in the
#   virtual-species study. The RMSE estimator error is defined as the
#   difference between the estimated RMSE and the true deployment RMSE.
#   Higher values indicate greater variability of the estimator across
#   simulation replicates. Results are shown by sampling design (columns)
#   and model type (rows).
# }
# \label{fig:sd_rmse_error_vs}
# \end{figure}

p3 <- ggplot(mean_tbl, aes(x = estimator_lab, y = sd_rmse_error)) +
  geom_point(na.rm = TRUE) +
  coord_flip() +
  facet_grid(model ~ sampling_design, drop = FALSE) +
  theme_bw() +
  labs(
    x = NULL,
    y = "Standard deviation of RMSE estimator error"
  )

print(p3)
save_plot(p3, "vsfig3.png", width = 9, height = 4.5, fig_dir = fig_dir)
p3_main <- p3 %+% principal_tbl
save_plot(p3_main, "vsfig_main_sd.png", width = 9, height = 4, fig_dir = fig_dir)

# Combined bias--variability criterion, without clipping the error axis.
p_rmsee <- ggplot(mean_tbl, aes(x = estimator_lab, y = rmse_of_rmse_error)) +
  geom_point(na.rm = TRUE) + coord_flip() +
  scale_y_continuous(breaks = seq(0, 0.15, by = 0.05)) +
  facet_grid(model ~ sampling_design, drop = FALSE) + theme_bw() +
  labs(x = NULL, y = "Root mean squared RMSE estimation error")
save_plot(p_rmsee, "vsfig_rmsee.png", width = 9, height = 4.5, fig_dir = fig_dir)
