# -------------------------------------------------------------------------
# Virtual-species illustration: sampling designs and prediction maps
#
# Purpose:
#   Create a 3 x 3 figure showing the simulated response surface and model
#   predictions across three sampling designs (random, clustered, biased).
#
# Inputs:
#   - species_vdata.gpkg:
#       * layer "sampling_polygon"
#       * layer "landscape_grid"
#
# Data note:
#   If these files are not included in the repository, they can be obtained
#   from the NNDMpaper GitHub repository:
#   https://github.com/carlesmila/NNDMpaper
#
# Output:
#   - Figure file written to `vs_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - This script is for visual illustration only.
#   - Default model settings are taken from `vs_model_registry`, but can be
#     overridden explicitly via `rf_args` and `lm_args`.
#   - The settings below reflect those used for the figure in the paper.
# -------------------------------------------------------------------------

devtools::load_all()

library(sf)
library(ggplot2)
library(patchwork)
library(viridis)
library(grid)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

data_dir <- "inst/extdata"
figure_dir <- "vs_figures"

if (!dir.exists(figure_dir)) {
  dir.create(figure_dir, recursive = TRUE)
}

# -------------------------------------------------------------------------
# Load virtual-species study data
# -------------------------------------------------------------------------

spoly <- sf::st_read(
  dsn = file.path(data_dir, "species_vdata.gpkg"),
  layer = "sampling_polygon"
)

wgrid <- sf::st_read(
  dsn = file.path(data_dir, "species_vdata.gpkg"),
  layer = "landscape_grid"
)

# -------------------------------------------------------------------------
# Explicit figure settings (paper figure)
# -------------------------------------------------------------------------

vs_response <- "outcome"
vs_predictors <- setdiff(paste0("bio", 1:19), "bio7")

vs_designs <- c("random", "clustered", "biased")
vs_n_sample <- 200
vs_iter_seed <- 12345

# Use model-registry defaults unless explicitly overridden here.
rf_fit_args <- list()
lm_fit_args <- list()

save_file <- file.path(figure_dir, "vsfig1.png")

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------

drop_geom <- function(x) {
  if (inherits(x, "sf")) sf::st_drop_geometry(x) else x
}

add_xy_if_needed <- function(x) {
  if (inherits(x, "sf") && !all(c("x", "y") %in% names(x))) {
    xy <- sf::st_coordinates(x)
    x$x <- xy[, 1]
    x$y <- xy[, 2]
  }
  x
}

plot_field_map <- function(field_dat,
                           sample_dat,
                           value_col = "outcome",
                           title = NULL,
                           fill_limits = NULL,
                           point_size = 1.2,
                           point_stroke = 0.35) {
  field_dat <- add_xy_if_needed(field_dat)
  sample_dat <- add_xy_if_needed(sample_dat)

  field_df <- drop_geom(field_dat)
  sample_df <- drop_geom(sample_dat)

  field_df <- field_df[order(field_df$y, field_df$x), , drop = FALSE]

  ggplot2::ggplot(
    field_df,
    ggplot2::aes(
      x = .data[["x"]],
      y = .data[["y"]],
      fill = .data[[value_col]]
    )
  ) +
    ggplot2::geom_raster() +
    ggplot2::coord_equal() +
    viridis::scale_fill_viridis(
      option = "D",
      limits = fill_limits,
      oob = scales::squish,
      name = "Response"
    ) +
    ggplot2::geom_point(
      data = sample_df,
      ggplot2::aes(x = .data[["x"]], y = .data[["y"]]),
      inherit.aes = FALSE,
      shape = 3,
      size = point_size,
      stroke = point_stroke,
      colour = "black"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(size = 11, face = "bold")
    ) +
    ggplot2::labs(title = title, fill = NULL)
}

make_row_label <- function(label) {
  patchwork::wrap_elements(
    grid::textGrob(
      label,
      rot = 90,
      gp = grid::gpar(fontsize = 11, fontface = "bold")
    )
  )
}

# -------------------------------------------------------------------------
# Prediction helper
# -------------------------------------------------------------------------

# Fit a VS model and predict on the full grid.
# By default, this uses the settings stored in vs_model_registry.
# Any script-level overrides are merged into a temporary registry.
predict_grid_map_vs <- function(sim_obj,
                                model = c("rf", "lm"),
                                response,
                                predictors,
                                model_args = list(),
                                registry = vs_model_registry) {
  model <- match.arg(model)

  sample_dat <- sim_obj$data$sample
  grid_dat   <- sim_obj$data$grid

  registry_use <- registry
  registry_use[[model]]$fit_args <- utils::modifyList(
    registry_use[[model]]$fit_args %||% list(),
    model_args
  )

  fit_obj <- fit_model_vs(
    train_dat = sample_dat,
    model = model,
    response = response,
    predictors = predictors,
    registry = registry_use
  )

  pred_obj <- predict_model_vs(
    fit_obj = fit_obj,
    newdata = grid_dat,
    registry = registry_use,
    return_type = "full"
  )

  grid_pred <- grid_dat
  grid_pred$pred <- pred_obj$pred

  list(
    fit = fit_obj,
    grid_pred = grid_pred
  )
}

# -------------------------------------------------------------------------
# Main function
# -------------------------------------------------------------------------

create_virtual_species_map_figure <- function(
    wgrid,
    spoly,
    n = 200,
    designs = c("random", "clustered", "biased"),
    response = "outcome",
    predictors = setdiff(paste0("bio", 1:19), "bio7"),
    rf_args = list(),
    lm_args = list(),
    iter_seed = 1,
    save_file = NULL) {

  stopifnot(length(designs) == 3)

  set.seed(iter_seed)

  sims <- make_virtual_species_simulation_iteration(
    wgrid = wgrid,
    spoly = spoly,
    n = n,
    designs = designs,
    response = response,
    predictors = predictors
  )

  rf_preds <- vector("list", length(designs))
  lm_preds <- vector("list", length(designs))
  names(rf_preds) <- designs
  names(lm_preds) <- designs

  for (d in designs) {
    rf_preds[[d]] <- predict_grid_map_vs(
      sim_obj = sims[[d]],
      model = "rf",
      response = response,
      predictors = predictors,
      model_args = rf_args
    )

    lm_preds[[d]] <- predict_grid_map_vs(
      sim_obj = sims[[d]],
      model = "lm",
      response = response,
      predictors = predictors,
      model_args = lm_args
    )
  }

  # Common color scale across truth and predictions
  all_vals <- c(
    unlist(lapply(sims, function(x) x$data$grid[[response]])),
    unlist(lapply(rf_preds, function(x) x$grid_pred$pred)),
    unlist(lapply(lm_preds, function(x) x$grid_pred$pred))
  )
  fill_limits <- range(all_vals, na.rm = TRUE)

  design_titles <- c(
    random = "Random sampling",
    clustered = "Clustered sampling",
    biased = "Biased sampling"
  )
  col_titles <- design_titles[designs]

  # Row 1: true field
  p11 <- plot_field_map(
    sims[[designs[1]]]$data$grid,
    sims[[designs[1]]]$data$sample,
    value_col = response,
    title = col_titles[1],
    fill_limits = fill_limits
  )
  p12 <- plot_field_map(
    sims[[designs[2]]]$data$grid,
    sims[[designs[2]]]$data$sample,
    value_col = response,
    title = col_titles[2],
    fill_limits = fill_limits
  )
  p13 <- plot_field_map(
    sims[[designs[3]]]$data$grid,
    sims[[designs[3]]]$data$sample,
    value_col = response,
    title = col_titles[3],
    fill_limits = fill_limits
  )

  # Row 2: random forest
  p21 <- plot_field_map(
    rf_preds[[designs[1]]]$grid_pred,
    sims[[designs[1]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )
  p22 <- plot_field_map(
    rf_preds[[designs[2]]]$grid_pred,
    sims[[designs[2]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )
  p23 <- plot_field_map(
    rf_preds[[designs[3]]]$grid_pred,
    sims[[designs[3]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )

  # Row 3: linear model
  p31 <- plot_field_map(
    lm_preds[[designs[1]]]$grid_pred,
    sims[[designs[1]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )
  p32 <- plot_field_map(
    lm_preds[[designs[2]]]$grid_pred,
    sims[[designs[2]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )
  p33 <- plot_field_map(
    lm_preds[[designs[3]]]$grid_pred,
    sims[[designs[3]]]$data$sample,
    value_col = "pred",
    fill_limits = fill_limits
  )

  lab1 <- make_row_label("Simulated response")
  lab2 <- make_row_label("Random forest")
  lab3 <- make_row_label("Linear model")

  row1 <- lab1 + p11 + p12 + p13 + patchwork::plot_layout(widths = c(0.08, 1, 1, 1))
  row2 <- lab2 + p21 + p22 + p23 + patchwork::plot_layout(widths = c(0.08, 1, 1, 1))
  row3 <- lab3 + p31 + p32 + p33 + patchwork::plot_layout(widths = c(0.08, 1, 1, 1))

  fig <- (row1 / row2 / row3) +
    patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "right")

  if (!is.null(save_file)) {
    ggplot2::ggsave(
      filename = save_file,
      plot = fig,
      width = 9,
      height = 7,
      dpi = 300
    )
  }

  fig
}

# -------------------------------------------------------------------------
# Example usage
# -------------------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_sampling_design_prediction_maps_vs.png}
# \caption{
#   Illustration of sampling designs and resulting model predictions in the
#   virtual-species setting. Columns correspond to sampling designs (random,
#   clustered, and biased), and rows show the true virtual-species distribution
#   (top), predictions from a random forest model (middle), and predictions
#   from a linear model (bottom). Black crosses indicate sample locations used
#   for model training. A common color scale is used across all panels to
#   facilitate direct comparison.
# }
# \label{fig:vs_sampling_design_maps}
# \end{figure}

fig_maps <- create_virtual_species_map_figure(
  wgrid = wgrid,
  spoly = spoly,
  n = vs_n_sample,
  designs = vs_designs,
  response = vs_response,
  predictors = vs_predictors,
  rf_args = rf_fit_args,
  lm_args = lm_fit_args,
  iter_seed = vs_iter_seed,
  save_file = save_file
)

print(fig_maps)
