#' Virtual-species example data for simulation studies
#'
#' Spatial data used in the virtual-species simulation experiments. The dataset
#' comprises a raster stack of environmental predictors and vector layers
#' defining the study domain and candidate sampling locations.
#'
#' @details
#' The dataset consists of the following components stored in the package
#' \code{data/} directory:
#'
#' \describe{
#'   \item{\code{species_stack.grd/.gri}}{Raster stack of environmental predictor
#'   variables (e.g., bioclimatic variables).}
#'   \item{\code{species_vdata.gpkg}}{GeoPackage containing:
#'     \describe{
#'       \item{\code{sampling_polygon}}{Polygon defining the study area.}
#'       \item{\code{landscape_grid}}{Point grid representing the target
#'       population for simulation.}
#'     }
#'   }
#' }
#'
#' These data are used to generate virtual-species responses and to evaluate
#' spatial cross-validation strategies under controlled sampling designs.
#'
#' @section Data access:
#' The data are not loaded automatically. They can be accessed as follows:
#' \preformatted{
#' spoly <- sf::st_read(dsn = "data/species_vdata.gpkg",
#'                      layer = "sampling_polygon")
#'
#' wclim <- raster::stack("data/species_stack.grd")
#'
#' wgrid <- sf::st_read(dsn = "data/species_vdata.gpkg",
#'                      layer = "landscape_grid")
#' }
#'
#' @section Source:
#' Sourced from the data provided in the NNDM study repository:
#' \url{https://github.com/carlesmila/NNDMpaper}, archived in Zenodo \url{https://doi.org/10.5281/zenodo.6366985} under an unspecified open licence; included here for reproducibility.
#'
#' @section Notes:
#' File paths are relative to the package root. When using the installed package,
#' use \code{system.file()} to locate the files:
#' \preformatted{
#' f <- system.file("data", package = "TWCVpaper")
#' spoly <- sf::st_read(dsn = file.path(f, "species_vdata.gpkg"),
#'                      layer = "sampling_polygon")
#' }
#'
#' @docType data
#' @name virtual_species_data
NULL
