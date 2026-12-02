#' NO2 case-study data for deployment-oriented validation
#'
#' Spatial input data used in the 2018 NO2 case study over Germany. The
#' datasets comprise annual mean NO2 concentrations at monitoring stations
#' and a stack of environmental raster layers on a regular 2 km grid in
#' WGS 84 / UTM zone 32N (EPSG:32632).
#'
#' @details
#' The following analysis-ready input files are stored in the repository's
#' \code{inst/extdata/} directory (\code{extdata/} in the installed package):
#'
#' \describe{
#'   \item{\code{no2_2018.gpkg}}{GeoPackage containing monitoring station
#'   locations, annual mean NO2 concentrations (\code{annual_mean}), and
#'   previously extracted covariates.}
#'   \item{\code{no2_grids.tif}}{GeoTIFF raster stack containing elevation,
#'   land cover, population counts and auxiliary spatial variables on the
#'   prediction grid.}
#' }
#'
#' These files preserve the numerical inputs to the case-study workflow.
#' They are processed derivatives of the upstream data products rather than
#' copies of the original third-party downloads. Auxiliary variables retained
#' from earlier data preparation workflows are not necessarily used in the
#' present analysis.
#'
#' @section Data access:
#' The files are not loaded automatically. In the installed package, they
#' can be accessed as follows:
#' \preformatted{
#' dpath <- system.file("extdata", package = "TWCVpaper")
#' grid_rast <- terra::rast(file.path(dpath, "no2_grids.tif"))
#' sample_sf <- sf::st_read(file.path(dpath, "no2_2018.gpkg"))
#' }
#' When working from the repository root, use \code{inst/extdata} instead.
#'
#' @section Original source files:
#' The original annual NO2 statistics spreadsheet (reported filename
#' \code{no2_2028.xlsx}; reference year 2018) and the original station
#' metadata export \code{Bericht_EU_Meta_Stationen.csv} are archived in
#' the repository's \code{source_data/} directory. The original filename
#' of the spreadsheet should be checked against the archive. The GTOPO30
#' source tile \code{gt30w020n90.tif} is not duplicated in this directory;
#' it is available from the USGS data release cited below.
#'
#' @section Historical data preparation:
#' Annual station statistics were joined to station metadata by station code.
#' Station coordinates were projected to EPSG:32632. Elevation and CORINE land
#' cover were resampled to the 2 km grid using bilinear and nearest-neighbour
#' interpolation, respectively. A generalized boundary of Germany was used
#' to define the spatial mask. Eurostat/GISCO population grid-cell centre
#' points were transformed to the target CRS and rasterized onto the same
#' grid using the attribute \code{TOT_P_2018}.
#'
#' @section Predictor preparation and use:
#' The function \code{prepare_no2_case_study()} calculates additional
#' predictors from the archived raster layers, extracts their values at
#' monitoring sites and removes incomplete cases. Both random forest and
#' homoskedastic kriging with external drift use the following five predictors:
#' \describe{
#'   \item{\code{elevation}}{Elevation from the resampled GTOPO30 DEM (m).}
#'   \item{\code{distcoast}}{Raster-based distance to CORINE cells with
#'   class codes 42, 43 or 44 (m), as implemented in the current
#'   \code{prepare_no2_case_study()} function. This describes the current
#'   calculation, not an independently verified historical derivation.}
#'   \item{\code{pop_dens_local}}{Locally smoothed population counts using
#'   a 3 by 3 kernel with weights (1, 2, 1; 2, 4, 2; 1, 2, 1) divided by 16.
#'   Despite the variable name, the input counts are not divided by cell area.}
#'   \item{\code{TRI}}{Mean absolute elevation difference between the central
#'   cell and its available neighbours in a 3 by 3 window (m), capped at 100.}
#'   \item{\code{TPI}}{Elevation of the central cell minus the mean elevation
#'   of its available neighbours in a 3 by 3 window (m), truncated to the
#'   interval from -100 to 100.}
#' }
#' The same five predictors serve as environmental task descriptors for
#' TWCV, together with nearest-neighbour prediction distance. The binary
#' urban indicator and geographic coordinate raster layers are not direct
#' model predictors.
#'
#' @section Sources and licences:
#' \describe{
#'   \item{NO2 annual station statistics (2018)}{Umweltbundesamt (UBA),
#'   DL-DE-BY 2.0. Current access to annual statistics:
#'   \url{https://luftdaten.umweltbundesamt.de/api-proxy/annualbalances/csv?component=5&year=2018&lang=de}.}
#'   \item{Monitoring station coordinates}{Umweltbundesamt, historical
#'   metadata export \code{Bericht_EU_Meta_Stationen.csv}, downloaded on
#'   2018-12-10 from
#'   \url{https://www.env-it.de/stationen/public/downloadRequest.do};
#'   DL-DE-BY 2.0.}
#'   \item{Elevation}{USGS EROS GTOPO30, source tile \code{gt30w020n90.tif};
#'   public domain. \url{https://doi.org/10.5066/F7DF6PQS}.}
#'   \item{Land cover}{Copernicus/EEA CORINE Land Cover 2018, 100 m raster,
#'   version V2020_20u1; CC-BY 4.0.
#'   \url{https://doi.org/10.2909/960998c1-1870-8051-6485205ebbac}.}
#'   \item{Population}{European Commission, Eurostat/GISCO, JRC-GEOSTAT
#'   2018 population estimates on the 2 km grid, attribute \code{TOT_P_2018}.
#'   See the provider's metadata and applicable terms of use at
#'   \url{https://ec.europa.eu/eurostat/web/gisco/geodata/grids}.}
#'   \item{Germany boundary}{Generalized polygon, most likely derived from
#'   the Thematic Mapping World Borders Dataset. The precise source version
#'   has not been established. The spatial mask is preserved in the archived
#'   raster stack.}
#' }
#'
#' @section Reproducibility:
#' The case-study workflow starts from the archived GeoPackage and GeoTIFF.
#' Predictor derivation, model fitting, validation and aggregation are
#' implemented in the package and accompanying scripts. Run the
#' \code{no2_} scripts in \code{inst/scripts/} in ascending numerical order
#' from the repository root. See the repository README and manuscript
#' supplement for further information on data provenance and preprocessing.
#'
#' @docType data
#' @name no2_case_study_data
NULL
