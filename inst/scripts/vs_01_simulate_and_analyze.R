# -------------------------------------------------------------------------
# Virtual-species simulation study: generate analysis results
#
# Purpose:
#   Run repeated virtual-species simulation experiments across multiple
#   sampling designs and prediction models, and save the resulting
#   deployment-oriented validation outputs to disk.
#
# Inputs:
#   - species_vdata.gpkg:
#       * layer "sampling_polygon"
#       * layer "landscape_grid"
#   - species_stack.grd / species_stack.gri
#
# Data note:
#   If these files are not included in the repository, they can be obtained
#   from the NNDMpaper GitHub repository:
#   https://github.com/carlesmila/NNDMpaper
#
# Output:
#   - RDS result files written to the directory specified by `out_dir`
#
# Notes:
#   - Run this script from the package/repository root directory.
#   - Existing result files are not overwritten unless `overwrite = TRUE`.
#   - Full result objects are saved (`save_full = TRUE`) for later inspection
#     but full results are almost 500 MB per iteration while reduced ones
#     are only 20 MB).
#   - The code runs serially but multiple jobs can run in parallel (with
#     `overwrite = FALSE`) since the order of execution is randomized.
# -------------------------------------------------------------------------

devtools::load_all()

library(sf)
library(raster)

# -------------------------------------------------------------------------
# Load virtual-species study data
# -------------------------------------------------------------------------

# Polygon delimiting the accessible sampling domain
spoly <- sf::st_read(
  dsn = "inst/extdata/species_vdata.gpkg",
  layer = "sampling_polygon"
)

# # Raster stack of environmental predictor variables
# wclim <- raster::stack("inst/extdata/species_stack.grd")

# Candidate grid of landscape locations used as target population
wgrid <- sf::st_read(
  dsn = "inst/extdata/species_vdata.gpkg",
  layer = "landscape_grid"
)

# -------------------------------------------------------------------------
# Define predictor sets and weighting specifications
# -------------------------------------------------------------------------

# Full set of predictors used for virtual-species model fitting
vs_predictors <- setdiff(paste0("bio", 1:19), "bio7")

# Reduced predictor subset used for TWCV balancing / raking
vs_raking_vars <- c(
  "bio1", "bio3", "bio4", "bio5",
  "bio8", "bio11", "bio12", "bio18"
)

# Variables used for IWCV density-ratio estimation
# Distance d is included explicitly.
vs_iwcv_vars <- c(vs_raking_vars, "d")

# TWCV specification used in the study
vs_twcv_specs <- make_twcv_specs(
  predictor_vars = vs_raking_vars,
  include_distance = TRUE,
  balance_by = 0.2,
  shrink_lambda = 0.2,
  name = "twcv_extended"
)

# -------------------------------------------------------------------------
# Run simulation study
# -------------------------------------------------------------------------

files <- run_virtual_species_simulations(
  n_iter = 100,                       # number of simulation repetitions
  wgrid = wgrid,
  spoly = spoly,
  out_dir = "vs_results",

  # Sampling setup
  n = 200,                            # sample size per repetition
  designs = c("random", "clustered", "biased"),

  # Prediction models
  models = c("rf", "lm"),

  # Weighting specifications
  twcv_specs = vs_twcv_specs,
  run_iwcv = TRUE,
  iwcv_vars = vs_iwcv_vars,

  # Validation designs
  cv_k = 10,
  knndm_k = 10,
  n_buffered_tasks = 1000,
  run_knndm_geo = TRUE,
  run_knndm_feature = TRUE,

  # File handling
  update_existing = FALSE,
  overwrite = FALSE,
  save_full = FALSE,

  # Logging
  verbose = 1
)

cat("Done.\n")

# # Inspect results, e.g.:
# obj <- readRDS("vs_results/vsim_iter_0004.rds")
# res <- obj$results$clustered$rf
