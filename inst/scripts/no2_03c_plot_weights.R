# -------------------------------------------------------------------------
# NO2 case study: weight diagnostics (case-collapsed cumulative weights)
#
# Purpose:
#   Extract case-collapsed cumulative weight diagnostics from the NO2 case
#   study and generate manuscript figures summarizing weight concentration for
#   selected estimators.
#
# Inputs:
#   - no2_results/res_no2.rds
#
# Outputs:
#   - Figure file written to `no2_figures/`
#   - Summary table written to `no2_summary/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file name is kept fixed because it is already used in the
#     manuscript.
#   - Weights do not depend on the fitted prediction model, so one
#     representative model result is sufficient.
# -------------------------------------------------------------------------

devtools::load_all()

library(ggplot2)
library(dplyr)
library(grid)
library(patchwork)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

results_dir <- "no2_results"
summary_dir <- "no2_summary"
fig_dir <- "no2_figures"

dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Load saved results
# -------------------------------------------------------------------------

res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))

# Weights do not depend on the fitted prediction model,
# so use one representative model object.
res_rep <- res_no2$results$rf

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

estimator_levels <- c(
  "random_iwcv",
  "random_twcv",
  "buffered_iwcv",
  "buffered_dwcv",
  "buffered_twcv"
)

estimator_labels <- c(
  random_iwcv = "Random CV IWCV",
  random_twcv = "Random CV TWCV",
  buffered_iwcv = "Buffered LOO IWCV",
  buffered_dwcv = "Buffered LOO DWCV",
  buffered_twcv = "Buffered LOO TWCV"
)

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

summarize_case_weight_vector <- function(w_case) {
  w_case <- as.numeric(w_case)
  w_case <- w_case[is.finite(w_case) & w_case >= 0]

  if (length(w_case) == 0) {
    return(data.frame(
      n_cases = 0,
      ess_case = NA_real_,
      ess_fraction_case = NA_real_,
      max_weight_case = NA_real_,
      q95_weight_case = NA_real_,
      gini_case = NA_real_,
      stringsAsFactors = FALSE
    ))
  }

  ess <- TWCVv1::effective_sample_size(w_case)

  data.frame(
    n_cases = length(w_case),
    ess_case = ess,
    ess_fraction_case = ess / length(w_case),
    max_weight_case = max(w_case),
    q95_weight_case = TWCVv1::q95_weight(w_case),
    gini_case = TWCVv1::gini_coefficient(w_case),
    stringsAsFactors = FALSE
  )
}

extract_case_collapsed_weight_diagnostics <- function(res) {
  rows <- list()
  kk <- 0L

  add_rows_from_block <- function(loss_df, weight_block, prefix) {
    if (is.null(loss_df) || is.null(weight_block)) return(NULL)

    for (nm in names(weight_block)) {
      ww <- weight_block[[nm]]
      wvec <- ww$weights %||% NULL
      if (is.null(wvec)) next

      w_case <- TWCVv1::collapse_to_case_weights(
        loss_df = loss_df,
        weights = wvec
      )

      diag_row <- summarize_case_weight_vector(w_case)

      kk <<- kk + 1L
      rows[[kk]] <<- cbind(
        data.frame(
          estimator = paste0(prefix, "_", sub("^twcv_extended$", "twcv", nm)),
          balancing_vars = paste(ww$balancing_vars %||% character(0), collapse = ","),
          stringsAsFactors = FALSE
        ),
        diag_row,
        stringsAsFactors = FALSE
      )
    }
  }

  # Random CV
  if (!is.null(res$cv_random) &&
      !is.null(res$cv_random$losses) &&
      !is.null(res$cv_random$weights)) {
    add_rows_from_block(
      loss_df = res$cv_random$losses,
      weight_block = res$cv_random$weights,
      prefix = "random"
    )
  }

  # Spatial CV
  if (!is.null(res$cv_spatial) &&
      !is.null(res$cv_spatial$losses) &&
      !is.null(res$cv_spatial$weights)) {
    add_rows_from_block(
      loss_df = res$cv_spatial$losses,
      weight_block = res$cv_spatial$weights,
      prefix = "spatial"
    )
  }

  # Buffered LOO
  if (!is.null(res$buffered_loo) &&
      !is.null(res$buffered_loo$results) &&
      !is.null(res$buffered_loo$results$losses) &&
      !is.null(res$buffered_loo$results$weights)) {
    add_rows_from_block(
      loss_df = res$buffered_loo$results$losses,
      weight_block = res$buffered_loo$results$weights,
      prefix = "buffered"
    )
  }

  # Geographical kNNDM
  if (!is.null(res$cv_knndm_geo) &&
      !is.null(res$cv_knndm_geo$losses) &&
      !is.null(res$cv_knndm_geo$weights)) {
    add_rows_from_block(
      loss_df = res$cv_knndm_geo$losses,
      weight_block = res$cv_knndm_geo$weights,
      prefix = "knndm_geo"
    )
  }

  # Feature-space kNNDM
  if (!is.null(res$cv_knndm_feature) &&
      !is.null(res$cv_knndm_feature$losses) &&
      !is.null(res$cv_knndm_feature$weights)) {
    add_rows_from_block(
      loss_df = res$cv_knndm_feature$losses,
      weight_block = res$cv_knndm_feature$weights,
      prefix = "knndm_feature"
    )
  }

  out <- dplyr::bind_rows(rows)

  if (!nrow(out)) {
    stop("No case-collapsed weight diagnostics could be extracted.", call. = FALSE)
  }

  out
}

plot_weight_diag_case <- function(dat,
                                  yvar,
                                  ylab,
                                  title = NULL,
                                  filename = NULL,
                                  hline = NULL,
                                  ylim = c(0, NA)) {
  p <- ggplot(dat, aes(x = estimator_lab, y = .data[[yvar]])) +
    { if (!is.null(hline)) geom_hline(yintercept = hline, linewidth = 0.5) } +
    geom_point(size = 2.5, na.rm = TRUE) +
    theme_bw() +
    labs(
      x = NULL,
      y = ylab,
      title = title
    )

  if (!is.null(ylim)) {
    p <- p + coord_flip(ylim = ylim)
  } else {
    p <- p + coord_flip()
  }

  print(p)

  if (!is.null(filename)) {
    save_plot(
      p,
      filename = filename,
      width = 8,
      height = 4,
      fig_dir = fig_dir
    )
  }

  p
}

# -------------------------------------------------------------------------
# Build diagnostics table
# -------------------------------------------------------------------------

wplot <- extract_case_collapsed_weight_diagnostics(res_rep)

wplot <- wplot %>%
  dplyr::filter(estimator %in% estimator_levels) %>%
  dplyr::mutate(
    estimator = factor(estimator, levels = estimator_levels),
    estimator_lab = factor(
      estimator_labels[estimator_levels][match(estimator, estimator_levels)],
      levels = estimator_labels[estimator_levels]
    )
  )

# -------------------------------------------------------------------------
# Figure 1:
# Effective sample size fraction (case-collapsed)
# -------------------------------------------------------------------------

# \caption{
# Effective sample size (ESS) based on case-collapsed cumulative calibration
# weights in the NO$_2$ case study. For repeated-task validation designs, the
# same observation may contribute to several weighted validation tasks. This
# diagnostic therefore summarizes the effective number of distinct observations
# that carry cumulative influence after collapsing weights to the case level.
# Lower values indicate stronger concentration of influence on a small subset
# of monitoring sites.
# }
# \label{fig:no2_ess_fraction_case}

p_ess_case <- plot_weight_diag_case(
  dat = wplot,
  yvar = "ess_fraction_case",
  ylab = "ESS / n",
  title = NULL
)

# -------------------------------------------------------------------------
# Figure 2:
# 95th percentile of case-collapsed weights
# -------------------------------------------------------------------------

p_q95_case <- plot_weight_diag_case(
  dat = wplot,
  yvar = "q95_weight_case",
  ylab = "95th percentile weight",
  title = NULL
)

print(p_ess_case + p_q95_case)

save_plot(
  p_ess_case + p_q95_case,
  filename = "aqsfig2.png",
  width = 7,
  height = 2,
  fig_dir = fig_dir
)

# -------------------------------------------------------------------------
# Save summary table
# -------------------------------------------------------------------------

weight_summary_case <- wplot %>%
  dplyr::select(
    estimator,
    balancing_vars,
    n_cases,
    ess_case,
    ess_fraction_case,
    q95_weight_case,
    gini_case,
    max_weight_case
  )

saveRDS(
  weight_summary_case,
  file.path(summary_dir, "no2_weight_diagnostics_case_summary.rds")
)
