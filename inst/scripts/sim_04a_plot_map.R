# -------------------------------------------------------------------------
# Simulation study: sampling-design and prediction maps
#
# Purpose:
#   Create a 3 x 3 figure showing the simulated response field and model
#   predictions across three selected simulation scenarios, typically chosen
#   to illustrate different sampling designs.
#
# Inputs:
#   - Simulation files in `sim_simulations/`
#
# Outputs:
#   - Figure file written to `sim_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - This script uses existing simulation files rather than generating new
#     data.
#   - Default model settings are taken from the current simulation-study
#     model code via `fit_model_sim()` and `predict_model_sim()`.
#   - Figure file names are kept fixed because they are already used in the
#     manuscript.
# -------------------------------------------------------------------------

devtools::load_all()

library(ggplot2)
library(patchwork)
library(viridis)
library(grid)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

simulation_dir <- "sim_simulations"
fig_dir <- "sim_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# User settings
# -------------------------------------------------------------------------

# Selected scenarios shown in the paper figure
map_configs <- list(
  list(sampling_design = "random",    trend_scenario = "strong", eps_range = 0.10, replicate = 1),
  list(sampling_design = "clustered", trend_scenario = "strong", eps_range = 0.10, replicate = 1),
  list(sampling_design = "biased",    trend_scenario = "strong", eps_range = 0.10, replicate = 1)
)

save_file <- file.path(fig_dir, "fig1.png")

# -------------------------------------------------------------------------
# Helpers
# -------------------------------------------------------------------------


make_row_label <- function(label) {
  patchwork::wrap_elements(
    grid::textGrob(
      label,
      rot = 90,
      gp = grid::gpar(fontsize = 11, fontface = "bold")
    )
  )
}

predict_grid_map_sim <- function(sim_obj,
                                 model = c("rf", "ked"),
                                 response = "z",
                                 predictors = c("x1", "x2"),
                                 ...) {
  model <- match.arg(model)

  sample_dat <- sim_obj$data$sample
  grid_dat   <- sim_obj$data$grid

  predictors <- intersect(predictors, intersect(names(sample_dat), names(grid_dat)))

  fit_obj <- fit_model_sim(
    sample_dat = sample_dat,
    model = model,
    response = response,
    predictors = predictors,
    ...
  )

  pred_obj <- predict_model_sim(
    fit_obj = fit_obj,
    newdata = grid_dat,
    return_type = "full"
  )

  grid_pred <- grid_dat
  grid_pred$pred <- pred_obj$pred

  list(
    fit = fit_obj,
    grid_pred = grid_pred
  )
}

make_col_title <- function(cfg) {
  paste0(
    tools::toTitleCase(cfg$sampling_design),
    "\n",
    ifelse(cfg$trend_scenario == "weak", "weak trend", "strong trend"),
    ", \u03c1 = ", cfg$eps_range
  )
}

# -------------------------------------------------------------------------
# Main function
# -------------------------------------------------------------------------

create_sampling_design_map_figure_from_files <- function(
    configs = list(
      list(sampling_design = "random",    trend_scenario = "strong", eps_range = 0.10, replicate = 1),
      list(sampling_design = "clustered", trend_scenario = "strong", eps_range = 0.10, replicate = 1),
      list(sampling_design = "biased",    trend_scenario = "strong", eps_range = 0.10, replicate = 1)
    ),
    simulations_dir = "sim_simulations",
    save_file = NULL,
    response = "z",
    predictors = c("x1", "x2")) {

  stopifnot(length(configs) == 3)

  sims <- vector("list", 3)
  rf_preds <- vector("list", 3)
  ked_preds <- vector("list", 3)

  for (j in seq_along(configs)) {
    cfg <- configs[[j]]

    fname <- make_simulation_name(
      sampling_design = cfg$sampling_design,
      trend_scenario = cfg$trend_scenario,
      eps_range = cfg$eps_range,
      replicate = cfg$replicate
    )

    fpath <- file.path(simulations_dir, fname)

    if (!file.exists(fpath)) {
      stop("Simulation file not found: ", fpath, call. = FALSE)
    }

    sims[[j]] <- readRDS(fpath)

    rf_preds[[j]] <- predict_grid_map_sim(
      sim_obj = sims[[j]],
      model = "rf",
      response = response,
      predictors = predictors
    )

    ked_preds[[j]] <- predict_grid_map_sim(
      sim_obj = sims[[j]],
      model = "ked",
      response = response,
      predictors = predictors
    )
  }

  # Common color scale across truth and predictions
  all_vals <- c(
    unlist(lapply(sims, function(x) x$data$grid[[response]])),
    unlist(lapply(rf_preds, function(x) x$grid_pred$pred)),
    unlist(lapply(ked_preds, function(x) x$grid_pred$pred))
  )
  fill_limits <- range(all_vals, na.rm = TRUE)

  col_titles <- vapply(configs, make_col_title, character(1))

  # Row 1: simulated field
  p11 <- plot_field_map(sims[[1]]$data$grid, sims[[1]]$data$sample, response, col_titles[1], fill_limits)
  p12 <- plot_field_map(sims[[2]]$data$grid, sims[[2]]$data$sample, response, col_titles[2], fill_limits)
  p13 <- plot_field_map(sims[[3]]$data$grid, sims[[3]]$data$sample, response, col_titles[3], fill_limits)

  # Row 2: random forest
  p21 <- plot_field_map(rf_preds[[1]]$grid_pred, sims[[1]]$data$sample, "pred", NULL, fill_limits)
  p22 <- plot_field_map(rf_preds[[2]]$grid_pred, sims[[2]]$data$sample, "pred", NULL, fill_limits)
  p23 <- plot_field_map(rf_preds[[3]]$grid_pred, sims[[3]]$data$sample, "pred", NULL, fill_limits)

  # Row 3: regression-kriging
  p31 <- plot_field_map(ked_preds[[1]]$grid_pred, sims[[1]]$data$sample, "pred", NULL, fill_limits)
  p32 <- plot_field_map(ked_preds[[2]]$grid_pred, sims[[2]]$data$sample, "pred", NULL, fill_limits)
  p33 <- plot_field_map(ked_preds[[3]]$grid_pred, sims[[3]]$data$sample, "pred", NULL, fill_limits)

  lab1 <- make_row_label("Simulated field")
  lab2 <- make_row_label("Random forest")
  lab3 <- make_row_label("Regression-kriging")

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
      width = 8,
      height = 7.5,
      dpi = 300
    )
  }

  fig
}

# -------------------------------------------------------------------------
# Create map for paper
# -------------------------------------------------------------------------

fig_maps <- create_sampling_design_map_figure_from_files(
  configs = map_configs,
  simulations_dir = simulation_dir,
  save_file = save_file
)

print(fig_maps)
