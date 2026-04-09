# -------------------------------------------------------------------------
# NO2 case study: semivariograms of linear-model residuals
#
# Purpose:
#   Fit and compare empirical and modeled semivariograms of linear-model
#   residuals for the full NO2 monitoring network as well as for urban and
#   rural subsets of stations.
#
# Inputs:
#   - inst/extdata/no2_2018.gpkg
#   - inst/extdata/no2_grids.tif
#
# Outputs:
#   - Figure file written to `no2_figures/`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Figure file name is kept fixed because it is already used in the
#     manuscript.
#   - Urban stations are defined here as locations with
#     `pop_dens_local > 1000`.
# -------------------------------------------------------------------------

devtools::load_all()

library(ggplot2)
library(dplyr)
library(gstat)

# -------------------------------------------------------------------------
# Directory settings
# -------------------------------------------------------------------------

data_dir <- "inst/extdata"
fig_dir <- "no2_figures"

dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# -------------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------------

sample_file <- file.path(data_dir, "no2_2018.gpkg")
grid_file <- file.path(data_dir, "no2_grids.tif")

# -------------------------------------------------------------------------
# Analysis settings
# -------------------------------------------------------------------------

response_col <- "annual_mean"
pop_thr <- 1000

# Linear model used to obtain residuals
fo <- z ~ elevation + distcoast + pop_dens_local + TRI + TPI

# Semivariogram settings
svgm_settings <- list(
  Overall = list(
    width = 10000,
    cutoff = 200000,
    psill_frac = 0.2,
    nugget_frac = 0.8,
    range_init = 20000
  ),
  Urban = list(
    width = 15000,
    cutoff = 200000,
    psill_frac = 0.2,
    nugget_frac = 0.8,
    range_init = 20000
  ),
  Rural = list(
    width = 40000,
    cutoff = 200000,
    psill_frac = 0.1,
    nugget_frac = 0.9,
    range_init = 20000
  )
)

# -------------------------------------------------------------------------
# Prepare NO2 case-study data
# -------------------------------------------------------------------------

cs <- prepare_no2_case_study(
  sample_file = sample_file,
  grid_file = grid_file,
  response_col = response_col
)

dat_no2 <- prepare_no2_model_data(
  sample_sf = cs$sample_sf,
  grid_sf = cs$grid_sf
)

# -------------------------------------------------------------------------
# Fit linear model and compute residuals
# -------------------------------------------------------------------------

fit_lm <- stats::lm(fo, data = dat_no2$sample)
dat_no2$sample$resid_lm <- stats::residuals(fit_lm)

# -------------------------------------------------------------------------
# Define subsets
# -------------------------------------------------------------------------

sel_upr <- dat_no2$sample$pop_dens_local > pop_thr
sel_lwr <- !sel_upr
sel_all <- rep(TRUE, nrow(dat_no2$sample))

# -------------------------------------------------------------------------
# Helper to fit one semivariogram
# -------------------------------------------------------------------------

fit_residual_semivariogram <- function(data, sel, settings) {
  emp_svgm <- gstat::variogram(
    resid_lm ~ 1,
    data = data[sel, ],
    width = settings$width,
    cutoff = settings$cutoff,
    locations = ~ x + y,
    cressie = TRUE
  )

  total_sill_init <- stats::var(data$resid_lm[sel])

  svgm_model <- gstat::vgm(
    psill = total_sill_init * settings$psill_frac,
    model = "Exp",
    range = settings$range_init,
    nugget = total_sill_init * settings$nugget_frac
  )

  fit_svgm <- gstat::fit.variogram(
    emp_svgm,
    svgm_model,
    fit.method = 2
  )

  list(
    empirical = emp_svgm,
    fitted = fit_svgm
  )
}

# -------------------------------------------------------------------------
# Fit semivariograms
# -------------------------------------------------------------------------

svgm_all <- fit_residual_semivariogram(
  data = dat_no2$sample,
  sel = sel_all,
  settings = svgm_settings$Overall
)

svgm_upr <- fit_residual_semivariogram(
  data = dat_no2$sample,
  sel = sel_upr,
  settings = svgm_settings$Urban
)

svgm_lwr <- fit_residual_semivariogram(
  data = dat_no2$sample,
  sel = sel_lwr,
  settings = svgm_settings$Rural
)

# Optional console inspection
print(summary(fit_lm))
print(svgm_all$fitted)
print(svgm_upr$fitted)
print(svgm_lwr$fitted)

# -------------------------------------------------------------------------
# Build plotting data
# -------------------------------------------------------------------------

emp_df <- dplyr::bind_rows(
  data.frame(
    dist_km = svgm_all$empirical$dist / 1000,
    gamma = svgm_all$empirical$gamma,
    group = "Overall"
  ),
  data.frame(
    dist_km = svgm_upr$empirical$dist / 1000,
    gamma = svgm_upr$empirical$gamma,
    group = "Urban"
  ),
  data.frame(
    dist_km = svgm_lwr$empirical$dist / 1000,
    gamma = svgm_lwr$empirical$gamma,
    group = "Rural"
  )
)

make_vgm_line_df <- function(vgm_model, group, maxdist = 200000, n = 500) {
  line <- gstat::variogramLine(vgm_model, maxdist = maxdist, n = n)
  data.frame(
    dist_km = line$dist / 1000,
    gamma = line$gamma,
    group = group
  )
}

fit_df <- dplyr::bind_rows(
  make_vgm_line_df(svgm_all$fitted, "Overall"),
  make_vgm_line_df(svgm_upr$fitted, "Urban"),
  make_vgm_line_df(svgm_lwr$fitted, "Rural")
)

# -------------------------------------------------------------------------
# Plot semivariograms
# -------------------------------------------------------------------------

p_svgm <- ggplot() +
  geom_line(
    data = fit_df,
    aes(x = dist_km, y = gamma, color = group, linetype = group),
    linewidth = 0.8
  ) +
  geom_point(
    data = emp_df %>% dplyr::filter(group == "Overall"),
    aes(x = dist_km, y = gamma, shape = group, fill = group),
    size = 2.2,
    color = "black"
  ) +
  geom_point(
    data = emp_df %>% dplyr::filter(group == "Urban"),
    aes(x = dist_km, y = gamma, shape = group, fill = group),
    size = 2.8,
    color = "red",
    stroke = 0
  ) +
  geom_point(
    data = emp_df %>% dplyr::filter(group == "Rural"),
    aes(x = dist_km, y = gamma, shape = group, fill = group),
    size = 2.8,
    color = "blue",
    stroke = 0
  ) +
  scale_color_manual(
    name = "Modeled",
    values = c(
      "Overall" = "black",
      "Urban" = "red",
      "Rural" = "blue"
    )
  ) +
  scale_fill_manual(
    name = "Empirical",
    values = c(
      "Overall" = "black",
      "Urban" = "red",
      "Rural" = "blue"
    )
  ) +
  scale_shape_manual(
    name = "Empirical",
    values = c(
      "Overall" = 16,
      "Urban" = 24,
      "Rural" = 25
    )
  ) +
  scale_linetype_manual(
    name = "Modeled",
    values = c(
      "Overall" = "solid",
      "Urban" = "solid",
      "Rural" = "solid"
    )
  ) +
  scale_x_continuous(
    limits = c(0, 200),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = c(0, 120),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "Lag distance (km)",
    y = expression("Residual semivariance  " * ((mu * g / m^3)^2))
  ) +
  theme_bw() +
  theme(
    legend.position = "right",
    plot.title = element_blank()
  )

print(p_svgm)

save_plot(
  p_svgm,
  "aqsfig1.png",
  width = 5,
  height = 3,
  fig_dir = fig_dir
)
