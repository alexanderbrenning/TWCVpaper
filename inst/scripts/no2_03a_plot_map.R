# -------------------------------------------------------------------------
# NO2 case study: Germany-wide prediction maps for RF and RK
#
# Purpose:
#   Create Germany-wide maps of predicted annual mean NO2 for the random
#   forest (RF) and regression-kriging (RK) models, using a common color
#   scale and showing monitoring stations as plus markers.
#
# Inputs:
#   - inst/extdata/no2_2018.gpkg
#   - inst/extdata/no2_grids.tif
#   - no2_analysis/no2_model-rf.rds
#   - no2_analysis/no2_model-ked.rds
#
# Outputs:
#   - Figure file written to `no2_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file name is kept fixed because it is already used in the
#     manuscript.
#   - Isolated one-cell gaps are filled for visualization only.
# -------------------------------------------------------------------------

devtools::load_all()

library(sf)
library(terra)
library(ggplot2)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

data_dir <- "inst/extdata"
analysis_dir <- "no2_analysis"
fig_dir <- "no2_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

sample_file <- file.path(data_dir, "no2_2018.gpkg")
grid_file <- file.path(data_dir, "no2_grids.tif")

rf_file <- file.path(analysis_dir, "no2_model-rf.rds")
rk_file <- file.path(analysis_dir, "no2_model-ked.rds")

# -------------------------------------------------------------------------
# Load prepared case-study data and saved model results
# -------------------------------------------------------------------------

cs <- prepare_no2_case_study(
  sample_file = sample_file,
  grid_file = grid_file,
  response_col = "annual_mean"
)

res_rf <- readRDS(rf_file)
res_rk <- readRDS(rk_file)

stations_sf <- cs$sample_sf

# -------------------------------------------------------------------------
# Rebuild prediction rasters on the original grid geometry
# -------------------------------------------------------------------------

# Use the first raster layer as a spatial template
r_template <- cs$grid_raster[[1]]
terra::values(r_template) <- NA_real_

pred_rf <- res_rf$grid_prediction$predictions
pred_rk <- res_rk$grid_prediction$predictions

# Truncate negative predictions for visualization
pred_rf[pred_rf < 0] <- 0
pred_rk[pred_rk < 0] <- 0

# The prepared grid sf corresponds to non-missing raster cells
xy_grid <- sf::st_coordinates(cs$grid_sf)
cell_ids <- terra::cellFromXY(r_template, xy_grid)

r_rf <- r_template
r_rk <- r_template

terra::values(r_rf)[cell_ids] <- pred_rf
terra::values(r_rk)[cell_ids] <- pred_rk

# -------------------------------------------------------------------------
# Fill isolated one-cell gaps for plotting
# -------------------------------------------------------------------------

fill_one_cell_gaps <- function(r, size = 3) {
  r_mean <- terra::focal(
    r,
    w = matrix(1, size, size),
    fun = function(x) {
      ii <- ceiling(size^2 / 2)
      center <- x[ii]
      neigh <- x[-ii]
      n_valid <- sum(is.finite(neigh))

      if (is.na(center) && n_valid >= 0.5 * size^2) {
        return(mean(neigh, na.rm = TRUE))
      }

      center
    },
    na.policy = "all",
    fillvalue = NA
  )

  terra::ifel(is.na(r), r_mean, r)
}

# Repeat the filling step a few times to close isolated one-cell gaps
r_rf_plot <- fill_one_cell_gaps(r_rf)
r_rk_plot <- fill_one_cell_gaps(r_rk)

r_rf_plot <- fill_one_cell_gaps(r_rf_plot)
r_rk_plot <- fill_one_cell_gaps(r_rk_plot)

r_rf_plot <- fill_one_cell_gaps(r_rf_plot)
r_rk_plot <- fill_one_cell_gaps(r_rk_plot)

names(r_rf_plot) <- "pred_no2"
names(r_rk_plot) <- "pred_no2"

pred_limits <- range(
  c(terra::values(r_rf_plot), terra::values(r_rk_plot)),
  na.rm = TRUE
)

# -------------------------------------------------------------------------
# Plot helpers
# -------------------------------------------------------------------------

make_map_theme <- function() {
  ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank()
    )
}

# -------------------------------------------------------------------------
# Build maps
# -------------------------------------------------------------------------

if (requireNamespace("tidyterra", quietly = TRUE)) {

  p_rf <- ggplot() +
    tidyterra::geom_spatraster(
      data = r_rf_plot,
      aes(fill = pred_no2)
    ) +
    geom_sf(
      data = stations_sf,
      shape = 3,
      size = 1.0,
      stroke = 0.35,
      color = "black"
    ) +
    scale_fill_viridis_c(
      name = expression(hat(NO)[2] * "  " * (mu * g / m^3)),
      limits = pred_limits,
      na.value = "white"
    ) +
    coord_sf(datum = NA) +
    make_map_theme() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = "Random forest")

  p_rk <- ggplot() +
    tidyterra::geom_spatraster(
      data = r_rk_plot,
      aes(fill = pred_no2)
    ) +
    geom_sf(
      data = stations_sf,
      shape = 3,
      size = 1.0,
      stroke = 0.35,
      color = "black"
    ) +
    scale_fill_viridis_c(
      name = expression(hat(NO)[2] * "  " * (mu * g / m^3)),
      limits = pred_limits,
      na.value = "white"
    ) +
    coord_sf(datum = NA) +
    make_map_theme() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = "Regression-kriging")

} else {

  # Fallback without tidyterra
  df_rf <- as.data.frame(r_rf_plot, xy = TRUE, na.rm = FALSE)
  df_rk <- as.data.frame(r_rk_plot, xy = TRUE, na.rm = FALSE)
  names(df_rf)[3] <- "pred_no2"
  names(df_rk)[3] <- "pred_no2"

  p_rf <- ggplot() +
    geom_raster(
      data = df_rf,
      aes(x = x, y = y, fill = pred_no2)
    ) +
    geom_sf(
      data = stations_sf,
      shape = 3,
      size = 1.0,
      stroke = 0.35,
      color = "black"
    ) +
    scale_fill_viridis_c(
      name = expression(hat(NO)[2] * "  " * (mu * g / m^3)),
      limits = pred_limits,
      na.value = "white"
    ) +
    coord_sf(datum = NA) +
    make_map_theme() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = "Random forest")

  p_rk <- ggplot() +
    geom_raster(
      data = df_rk,
      aes(x = x, y = y, fill = pred_no2)
    ) +
    geom_sf(
      data = stations_sf,
      shape = 3,
      size = 1.0,
      stroke = 0.35,
      color = "black"
    ) +
    scale_fill_viridis_c(
      name = expression(hat(NO)[2] * "  " * (mu * g / m^3)),
      limits = pred_limits,
      na.value = "white"
    ) +
    coord_sf(datum = NA) +
    make_map_theme() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA)
    ) +
    labs(title = "Regression-kriging")
}

# -------------------------------------------------------------------------
# Combine maps and save figure
# -------------------------------------------------------------------------

# \begin{figure}[t]
# \centering
# \includegraphics[width=\textwidth]{fig_no2_map_rf_vs_rk.png}
# \caption{
# Germany-wide prediction maps of annual mean NO$_2$ for the random forest
# (RF) and regression-kriging (RK) models. Predictions were rendered on the
# original raster grid, and isolated one-cell gaps were filled for
# visualization. Both panels use a common color scale. Monitoring stations are
# shown as plus symbols.
# }
# \label{fig:no2_map_rf_vs_rk}
# \end{figure}

if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Package 'patchwork' is required for the combined map figure.", call. = FALSE)
}

p_combined <- p_rf + p_rk +
  patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "right")

print(p_combined)

save_plot(
  p_combined,
  "aqfig1.png",
  width = 9,
  height = 5,
  fig_dir = fig_dir
)
