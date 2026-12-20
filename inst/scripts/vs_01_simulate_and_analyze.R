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
#   - Audit-ready compact results are saved (save_full = FALSE), including
#     losses, task descriptors, fold assignments and calibration weights.
#   - Move pre-audit results out of vs_results before the first run. A completed
#     audit-ready iteration can be skipped on restart. Do not start overlapping
#     jobs against the same directory: randomized ordering is not a file lock.
#   - The original simulation does not fix a random seed; fresh runs generate
#     new realizations. All sampling and model settings remain unchanged.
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

# Fail early if legacy, incomplete or incompatible results would be skipped.
# Read only one iteration at a time to avoid holding many large grids in RAM.
vs_out_dir <- "vs_results"
existing_files <- list.files(vs_out_dir, pattern = "^vsim_iter_.*\\.rds$", full.names = TRUE)
expected_designs <- c("random", "clustered", "biased")
expected_models <- c("rf", "lm")
required_blocks <- c("loocv", "cv_random", "cv_spatial", "cv_knndm_geo",
                     "cv_knndm_feature", "buffered_loo")
for (f in existing_files) {
  obj <- readRDS(f)
  valid <- identical(obj$diagnostics$format_version, 2L) &&
    identical(as.integer(obj$settings$n), 200L) &&
    setequal(names(obj$results), expected_designs) &&
    isTRUE(obj$settings$cv_k == 10) && isTRUE(obj$settings$knndm_k == 10)
  if (valid) {
    for (design in expected_designs) {
      valid <- valid && is.data.frame(obj$diagnostics$grid_tasks_by_design[[design]]) &&
        setequal(names(obj$results[[design]]), expected_models)
      for (model in expected_models) {
        rr <- obj$results[[design]][[model]]
        valid <- valid && !is.null(rr$deployment$deployment_risk) &&
          identical(rr$meta$twcv_specs, vs_twcv_specs) &&
          all(vapply(required_blocks, function(nm) {
            is.data.frame(rr[[nm]]$losses) && nrow(rr[[nm]]$losses) > 0L &&
              (nm == "loocv" || !is.null(rr[[nm]]$weights$twcv_extended$weights_raw))
          }, logical(1)))
      }
    }
  }
  if (!valid) {
    stop("Legacy, incomplete or incompatible result file: ", f,
         "\nMove the previous results directory aside before generating audit-ready results.",
         call. = FALSE)
  }
  rm(obj)
}

files <- run_virtual_species_simulations(
  n_iter = 100,                       # number of simulation repetitions
  wgrid = wgrid,
  spoly = spoly,
  out_dir = vs_out_dir,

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
