# -------------------------------------------------------------------------
# NO2 case study: scatterplot diagnostics for task weights
#
# Purpose:
#   Visualize how TWCV and IWCV weights vary with population and prediction
#   distance, as an interpretable alternative to a spatial map of weights.
#
# Inputs:
#   - no2_results/res_no2.rds
#
# Outputs:
#   - Figure file written to `no2_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Weights are model-independent for a given task design, so one
#     representative model result is sufficient.
# -------------------------------------------------------------------------

library(ggplot2)
library(dplyr)

results_dir <- "no2_results"
fig_dir <- "no2_figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

res_no2 <- readRDS(file.path(results_dir, "res_no2.rds"))
res_rep <- res_no2$results$rf

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

designs <- c(random = "Random", buffered_loo = "Target-buffered LOO")
methods <- c(twcv = "Target-weighted", iwcv = "Importance-weighted")
point_alpha <- 0.22
point_size <- 0.55
max_points_per_panel <- NULL
set.seed(42)

# -------------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------------

get_block <- function(design) {
  if (design == "buffered_loo") {
    return(res_rep$buffered_loo$results)
  }
  res_rep[[paste0("cv_", design)]]
}

# Percentiles are defined relative to the deployment distribution.
deployment_d <- res_rep$tasks$grid_tasks$d
if (is.null(deployment_d) || !length(deployment_d)) {
  stop("Deployment prediction distances could not be extracted.")
}
deployment_d <- deployment_d[is.finite(deployment_d) & deployment_d >= 0]
if (!length(deployment_d)) {
  stop("No finite, non-negative deployment prediction distances are available.")
}
d_ecdf <- stats::ecdf(deployment_d)

extract_weight_scatter <- function(design, method) {
  block <- get_block(design)
  if (is.null(block) || is.null(block$losses) || is.null(block$weights[[method]]$weights)) {
    message("Skipping missing result block: ", design, " / ", method)
    return(NULL)
  }

  dat <- block$losses
  w <- block$weights[[method]]$weights

  if (length(w) != nrow(dat) || any(!is.finite(w)) ||
      any(w < 0) || sum(w) <= 0) {
    stop("Invalid or misaligned weights: ", design, " / ", method)
  }
  # Normalize over ALL original tasks, including zero-weight tasks.
  norm_weight <- length(w) * w / sum(w)
  if (any(w == 0)) {
    message("Omitting ", sum(w == 0), " zero weights from log-scale plot: ",
            design, " / ", method)
  }
  keep <- is.finite(dat$pop_dens_local) & dat$pop_dens_local >= 0 &
    is.finite(dat$d) & dat$d >= 0 &
    is.finite(w) & w > 0
  dat <- dat[keep, , drop = FALSE]
  w <- as.numeric(w[keep])

  if (!nrow(dat) || length(w) != nrow(dat)) {
    message("Skipping empty or misaligned result block: ", design, " / ", method)
    return(NULL)
  }


  out <- data.frame(
    design = designs[[design]],
    method = methods[[method]],
    log_population = log1p(dat$pop_dens_local),
    normalized_weight = norm_weight[keep],
    distance_percentile = 100 * d_ecdf(dat$d)
  )

  if (!is.null(max_points_per_panel) && nrow(out) > max_points_per_panel) {
    out <- out[sample.int(nrow(out), max_points_per_panel), , drop = FALSE]
  }

  out
}

scatter_df <- bind_rows(
  lapply(names(designs), function(dd) {
    bind_rows(lapply(names(methods), function(mm) extract_weight_scatter(dd, mm)))
  })
)

if (!nrow(scatter_df)) {
  stop("No weight diagnostics could be assembled.")
}

scatter_df <- scatter_df %>%
  mutate(
    design = factor(design, levels = unname(designs)),
    method = factor(method, levels = unname(methods))
  )

# -------------------------------------------------------------------------
# Plot and save figure
# -------------------------------------------------------------------------

p_scatter <- ggplot(
  scatter_df,
  aes(x = log_population, y = normalized_weight, color = distance_percentile)
) +
  geom_hline(yintercept = 1, linetype = 2, linewidth = 0.4, color = "grey40") +
  geom_point(alpha = point_alpha, size = point_size) +
  scale_y_log10() +
  scale_color_viridis_c(
    option = "D",
    name = "Prediction\ndistance\npercentile",
    limits = c(0, 100)
  ) +
  facet_grid(method ~ design) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95")
  ) +
  labs(
    x = "log(1 + population count)",
    y = "Normalized weight"
  )

print(p_scatter)

ggsave(
  file.path(fig_dir, "aqsfig_weight_population_scatter.png"),
  p_scatter,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

# -------------------------------------------------------------------------
# Companion diagnostic: squared prediction errors by model and design.
# These are unweighted losses; the smooth describes the conditional mean
# in the validation tasks, not the deployment population. No model is refit.
# -------------------------------------------------------------------------
loss_parts <- list()
model_labels <- c(rf = "Random forest", ked = "Regression-kriging")
for (m in names(model_labels)) {
  rr <- res_no2$results[[m]]
  for (dd in names(designs)) {
    block <- if (dd == "buffered_loo") {
      rr$buffered_loo$results
    } else {
      rr$cv_random
    }
    dat <- block$losses
    if (is.null(dat) || !nrow(dat)) {
      next
    }
    if (!all(c("se", "d", "pop_dens_local") %in% names(dat))) {
      stop("Missing task descriptors or squared errors: ", m, " / ", dd)
    }
    keep <- is.finite(dat$se) & dat$se >= 0 &
      is.finite(dat$d) & dat$d >= 0 &
      is.finite(dat$pop_dens_local) & dat$pop_dens_local >= 0
    loss_parts[[length(loss_parts) + 1L]] <- data.frame(
      model = model_labels[[m]], design = designs[[dd]],
      log_population = log1p(dat$pop_dens_local[keep]),
      squared_error = dat$se[keep],
      distance_percentile = 100 * d_ecdf(dat$d[keep])
    )
  }
}
loss_df <- dplyr::bind_rows(loss_parts)
if (!nrow(loss_df)) {
  stop("No valid validation losses available.")
}
loss_df$model <- factor(loss_df$model, levels = unname(model_labels))
loss_df$design <- factor(loss_df$design, levels = unname(designs))
p_loss <- ggplot(loss_df, aes(x = log_population, y = squared_error)) +
  geom_point(aes(color = distance_percentile), alpha = point_alpha,
             size = point_size) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs"),
              se = FALSE, color = "black", linewidth = 0.8) +
  scale_color_viridis_c(option = "D", limits = c(0, 100),
                        name = "Prediction distance percentile") +
  facet_grid(model ~ design) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank()) +
  labs(x = "log(1 + population count)", y = "Squared prediction error")
print(p_loss)
ggsave(file.path(fig_dir, "aqsfig_loss_population_scatter.png"), p_loss,
       width = 8, height = 6, dpi = 300, bg = "white")
