# -------------------------------------------------------------------------
# Virtual-species simulation study: weight diagnostics
#
# Purpose:
#   Read raw virtual-species simulation results, extract weight diagnostics
#   for weighting-based estimators, and generate manuscript figures based on
#   case-collapsed and task-level weight summaries.
#
# Inputs:
#   - Raw iteration-level result files in `vs_results/`
#
# Outputs:
#   - Figure files written to `vs_figures/`
#   - Optional summary tables can be written to `vs_summary/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file names are kept fixed because they are already used in the
#     manuscript.
#   - Current active estimator selection matches the paper figure.
#   - Additional diagnostics (max weight, Gini) can be re-activated easily.
# -------------------------------------------------------------------------

devtools::load_all()

library(dplyr)
library(ggplot2)
library(grid)
library(patchwork)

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

filter_model <- "rf"   # set to NULL to keep all models

# Estimator specification table:
# - estimator: internal identifier
# - label: plot label
# - keep: whether the estimator is currently shown
#
# Current keep-selection matches the active manuscript figure.
estimator_spec <- data.frame(
  estimator = c(
    "random_iwcv", "random_dwcv", "random_twcv", "sep1",
    "spatial_iwcv", "spatial_dwcv", "spatial_twcv", "sep2",
    "knndm_geo_iwcv", "knndm_geo_dwcv", "knndm_geo_twcv", "sep3",
    "knndm_feature_iwcv", "knndm_feature_dwcv", "knndm_feature_twcv", "sep4",
    "buffered_iwcv", "buffered_dwcv", "buffered_twcv"
  ),
  label = c(
    "IW random CV", "DW random CV", "TW random CV", " ",
    "IW LOBOCV", "DW LOBOCV", "TW LOBOCV", "  ",
    "IW spatial kNNDM CV", "DW spatial kNNDM CV", "TW spatial kNNDM CV", "   ",
    "IW feature kNNDM CV", "DW feature kNNDM CV", "TW feature kNNDM CV", "    ",
    "IW target-buffered LOO CV", "DW target-buffered LOO CV", "TW target-buffered LOO CV"
  ),
  keep = c(
    TRUE, FALSE, TRUE, FALSE,
    FALSE, FALSE, FALSE, FALSE,
    FALSE, FALSE, TRUE, FALSE,
    FALSE, FALSE, FALSE, FALSE,
    TRUE, TRUE, TRUE
  ),
  stringsAsFactors = FALSE
)

# Match the ordering of the weighted principal methods in the performance plots.
# Include TW spatial kNNDM; retain existing computed weight diagnostics.
principal_weight_ids <- c("buffered_twcv", "random_twcv", "knndm_geo_twcv", "buffered_iwcv",
                          "random_iwcv", "buffered_dwcv")
weight_order <- c(setdiff(estimator_spec$estimator, principal_weight_ids),
                  rev(principal_weight_ids))
estimator_spec <- estimator_spec[match(weight_order, estimator_spec$estimator), , drop = FALSE]

estimators_keep <- estimator_spec$estimator[estimator_spec$keep]

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

summarize_weight_diagnostics_vs <- function(x,
                                            group_vars = c("sampling_design", "estimator"),
                                            suffix = c("task", "case")) {
  suffix <- match.arg(suffix)

  ess_col <- paste0("ess_fraction_", suffix)
  max_col <- paste0("max_weight_", suffix)
  q95_col <- paste0("q95_weight_", suffix)
  gini_col <- paste0("gini_", suffix)

  safe_mean <- function(z) {
    z <- z[is.finite(z)]
    if (length(z) == 0) return(NA_real_)
    mean(z)
  }

  safe_median <- function(z) {
    z <- z[is.finite(z)]
    if (length(z) == 0) return(NA_real_)
    stats::median(z)
  }

  split_idx <- interaction(x[, group_vars], drop = TRUE, lex.order = TRUE)
  pieces <- split(x, split_idx)

  out <- lapply(pieces, function(d) {
    first <- d[1, group_vars, drop = FALSE]

    data.frame(
      first,
      n = nrow(d),
      frac_converged = mean(d$converged %in% TRUE, na.rm = TRUE),
      mean_iterations = safe_mean(d$iterations),
      median_iterations = safe_median(d$iterations),
      mean_ess_fraction = safe_mean(d[[ess_col]]),
      median_ess_fraction = safe_median(d[[ess_col]]),
      mean_max_weight = safe_mean(d[[max_col]]),
      mean_q95_weight = safe_mean(d[[q95_col]]),
      mean_gini = safe_mean(d[[gini_col]]),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}

make_plot_estimator_name <- function(scheme, weight_type) {
  prefix <- switch(
    scheme,
    cv_random = "random",
    cv_spatial = "spatial",
    cv_knndm_geo = "knndm_geo",
    cv_knndm_feature = "knndm_feature",
    buffered_loo = "buffered",
    stop("Unknown scheme: ", scheme, call. = FALSE)
  )

  suffix <- switch(
    weight_type,
    dwcv = "dwcv",
    iwcv = "iwcv",
    twcv_extended = "twcv",
    weight_type
  )

  paste(prefix, suffix, sep = "_")
}

diag_theme <- ggplot2::theme_bw()
box_fill <- "grey85"

plot_weight_diag <- function(dat,
                             yvar,
                             ylab,
                             title = NULL,
                             filename = NULL,
                             hline = NULL,
                             ylim = c(0, NA),
                             width = 10.5,
                             height = 4.8) {
  p <- ggplot2::ggplot(dat, ggplot2::aes(x = estimator_lab, y = .data[[yvar]]))

  if (!is.null(hline)) {
    p <- p + ggplot2::geom_hline(yintercept = hline, linewidth = 0.5)
  }

  p <- p +
    ggplot2::geom_boxplot(
      outlier.shape = NA,
      width = 0.7,
      fill = box_fill,
      na.rm = TRUE
    ) +
    ggplot2::coord_flip(ylim = ylim) +
    ggplot2::facet_grid(. ~ sampling_design) +
    diag_theme +
    ggplot2::labs(
      x = NULL,
      y = ylab,
      title = title
    )

  print(p)

  if (!is.null(filename)) {
    save_plot(p, filename = filename, width = width, height = height, fig_dir = fig_dir)
  }

  invisible(p)
}

# -------------------------------------------------------------------------
# Read and flatten saved results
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

rows <- list()
kk <- 0L

for (obj in res_list) {
  iter_id <- obj$iter_id %||% NA_integer_

  for (design in names(obj$results)) {
    for (model in names(obj$results[[design]])) {
      rr <- obj$results[[design]][[model]]

      scheme_map <- list(
        cv_random = rr$cv_random,
        cv_spatial = rr$cv_spatial,
        cv_knndm_geo = rr$cv_knndm_geo,
        cv_knndm_feature = rr$cv_knndm_feature,
        buffered_loo = rr$buffered_loo
      )

      for (scheme in names(scheme_map)) {
        ss <- scheme_map[[scheme]]
        if (is.null(ss) || is.null(ss$weights)) next

        for (weight_type in names(ss$weights)) {
          ww <- ss$weights[[weight_type]]
          if (is.null(ww)) next

          estimator_name <- make_plot_estimator_name(scheme, weight_type)
          if (!(estimator_name %in% estimators_keep)) next

          wvec <- ww$weights %||% NULL
          unit_id <- ww$unit_id %||% NULL

          # Task-level diagnostics
          ess_task <- if (!is.null(wvec)) effective_sample_size(wvec) else NA_real_
          n_tasks <- if (!is.null(wvec)) length(wvec) else NA_integer_

          # Case-collapsed diagnostics
          case_w <- if (!is.null(wvec) && !is.null(unit_id)) {
            collapse_weights_by_id(wvec, unit_id)
          } else {
            NULL
          }

          ess_case <- if (!is.null(case_w)) effective_sample_size(case_w) else NA_real_
          n_cases_unique <- if (!is.null(case_w)) length(case_w) else NA_integer_
          if (!is.null(case_w)) {
            n_original <- obj$settings$n %||% rr$meta$n_sample
            stopifnot(length(n_original) == 1L, is.finite(n_original),
                      length(case_w) <= n_original, all(is.finite(case_w)),
                      all(case_w >= 0), sum(case_w) > 0)
            case_w <- c(case_w, rep(0, n_original - length(case_w)))
            case_w <- case_w / mean(case_w)
          }

          kk <- kk + 1L
          rows[[kk]] <- data.frame(
            iter_id = iter_id,
            model = model,
            sampling_design = design,
            scheme = scheme,
            weight_type = weight_type,
            estimator = estimator_name,
            converged = ww$converged %||% NA,
            iterations = ww$iterations %||% NA_integer_,
            shrink_lambda = ww$shrink_lambda %||% NA_real_,

            # Task-level diagnostics
            n_tasks = n_tasks,
            ess_task = ess_task,
            ess_fraction_task = if (!is.na(ess_task) && !is.na(n_tasks) && n_tasks > 0) ess_task / n_tasks else NA_real_,
            max_weight_task = if (!is.null(wvec)) max(wvec, na.rm = TRUE) else NA_real_,
            q95_weight_task = if (!is.null(wvec)) q95_weight(wvec) else NA_real_,
            gini_task = if (!is.null(wvec)) gini_coefficient(wvec) else NA_real_,

            # Case-collapsed diagnostics
            n_cases = n_cases_unique,
            n_original = obj$settings$n %||% rr$meta$n_sample %||% NA_integer_,
            ess_case = ess_case,
            ess_fraction_case = if (is.finite(ess_case) && is.finite(obj$settings$n %||% rr$meta$n_sample %||% NA_real_) && (obj$settings$n %||% rr$meta$n_sample %||% 0) > 0) ess_case / (obj$settings$n %||% rr$meta$n_sample) else NA_real_,
            max_weight_case = if (!is.null(case_w)) max(case_w, na.rm = TRUE) else NA_real_,
            q95_weight_case = if (!is.null(case_w)) q95_weight(case_w) else NA_real_,
            gini_case = if (!is.null(case_w)) gini_coefficient(case_w) else NA_real_,

            balancing_vars = paste(ww$balancing_vars %||% character(0), collapse = ","),
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }
}

wplot <- dplyr::bind_rows(rows)

if (nrow(wplot) == 0) {
  stop("No weight-diagnostic rows could be constructed from saved results.", call. = FALSE)
}

# -------------------------------------------------------------------------
# Apply filters and labels
# -------------------------------------------------------------------------

if (!is.null(filter_model)) {
  wplot <- wplot[wplot$model %in% filter_model, , drop = FALSE]
}

if (nrow(wplot) == 0) {
  stop("No rows left after filtering.", call. = FALSE)
}

wplot$sampling_design <- factor(
  wplot$sampling_design,
  levels = c("random", "clustered", "biased"),
  labels = c("Random sampling", "Clustered sampling", "Biased sampling")
)

wplot$estimator <- factor(
  wplot$estimator,
  levels = estimator_spec$estimator
)

wplot$estimator_lab <- factor(
  estimator_spec$label[match(as.character(wplot$estimator), estimator_spec$estimator)],
  levels = estimator_spec$label
)

# -------------------------------------------------------------------------
# Optional summary tables
# -------------------------------------------------------------------------

weights_summary_case <- summarize_weight_diagnostics_vs(
  wplot,
  group_vars = c("sampling_design", "estimator"),
  suffix = "case"
)

weights_summary_task <- summarize_weight_diagnostics_vs(
  wplot,
  group_vars = c("sampling_design", "estimator"),
  suffix = "task"
)

saveRDS(weights_summary_case, file.path(summary_dir, "weights_summary_case_vs.rds"))
saveRDS(weights_summary_task, file.path(summary_dir, "weights_summary_task_vs.rds"))

# -------------------------------------------------------------------------
# Figure 1: ESS fraction and 95th-percentile weight (case-collapsed)
# -------------------------------------------------------------------------

# \caption{
# Effective sample size (ESS) based on case-collapsed cumulative weights in the
# virtual-species simulation study. For repeated-task generators such as
# buffered leave-one-out, this diagnostic accounts for the fact that the same
# observation may contribute to multiple weighted validation tasks. Lower
# values (relative to the original sample size) indicate stronger concentration of cumulative influence on a small
# subset of observations.
# }
# \label{fig:vs_ess_fraction_case}

p_ess_case <- plot_weight_diag(
  dat = wplot,
  yvar = "ess_fraction_case",
  ylab = "ESS / n"
)

# \caption{
# Distribution of the 95th percentile of case-collapsed cumulative weights in
# the virtual-species simulation study. This provides a robust summary of
# weight concentration after repeated use of the same observation across tasks
# has been accounted for.
# }
# \label{fig:vs_q95_weight_case}

p_q95_case <- plot_weight_diag(
  dat = wplot,
  yvar = "q95_weight_case",
  ylab = "95th percentile relative case weight"
)

print(p_ess_case / p_q95_case)
save_plot(
  p_ess_case / p_q95_case,
  filename = "vsfig4.png",
  width = 9,
  height = 4,
  fig_dir = fig_dir
)

# -------------------------------------------------------------------------
# Optional additional figures (currently inactive)
# -------------------------------------------------------------------------

# Example re-activations:
#
# p_max_case <- plot_weight_diag(
#   dat = wplot,
#   yvar = "max_weight_case",
#   ylab = "Maximum weight"
# )
#
# p_gini_case <- plot_weight_diag(
#   dat = wplot,
#   yvar = "gini_case",
#   ylab = "Gini coefficient",
#   ylim = c(0, 1)
# )
#
# save_plot(
#   p_max_case,
#   filename = "vsfigX.png",
#   width = 7,
#   height = 2.5,
#   fig_dir = fig_dir
# )
#
# save_plot(
#   p_gini_case,
#   filename = "vsfigY.png",
#   width = 7,
#   height = 2.5,
#   fig_dir = fig_dir
# )
