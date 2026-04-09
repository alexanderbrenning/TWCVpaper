#' NO2 case-study data for deployment-oriented validation
#'
#' Spatial data used in the NO2 case study over Germany. The dataset comprises
#' a raster stack of predictor variables across the study area and an
#' observation sample of annual mean NO2 concentrations at monitoring stations,
#' including extracted predictor values.
#'
#' @details
#' The dataset consists of the following components stored in the package
#' \code{data/} directory:
#'
#' \describe{
#'   \item{\code{no2_grid.tif}}{GeoTIFF raster stack of predictor variables
#'   covering Germany.}
#'   \item{\code{no2_2028.rds}}{R object containing an \code{sf} point sample of
#'   monitoring stations with annual mean NO2 concentration and corresponding
#'   predictor values.}
#' }
#'
#' These data are used for spatial prediction and deployment-oriented validation
#' in the NO2 case study.
#'
#' @section Data access:
#' The data are not loaded automatically. They can be accessed as follows:
#' \preformatted{
#' dpath <- system.file("data", package = "TWCVv1")
#'
#' grid_rast <- terra::rast(file.path(dpath, "no2_grid.tif"))
#' sample_sf <- readRDS(file.path(dpath, "no2_2018.rds"))
#' }
#'
#' @section Sources and licenses; see paper for detailed dataset descriptions:
#' \describe{
#'   \item{NO2 data}{Umweltbundesamt, licensed under DL-DE-BY 2.0.}
#'   \item{Monitoring station coordinates}{Umweltbundesamt (via env-it.de),
#'   licensed under DL-DE-BY 2.0.}
#'   \item{GTOPO30 elevation data}{USGS EROS, public domain.}
#'   \item{Population data}{SEDAC, open data (no restrictions known).}
#'   \item{Distance to coast}{Derived from Copernicus/EEA CORINE Land Cover
#'   2018, licensed under CC-BY 4.0.}
#' }
#'
#' @section Notes:
#' The \code{.rds} file is expected to contain an \code{sf} object with point
#' geometries and predictor values already matched to monitoring locations.
#'
#' @docType data
#' @name no2_case_study_data
NULL
