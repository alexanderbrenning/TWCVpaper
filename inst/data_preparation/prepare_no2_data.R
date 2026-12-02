# Historical upstream data preparation: Germany, NO2, 2018
# Reconstructed from the original multi-year preprocessing scripts.
# Not required for reproducing the manuscript: use inst/scripts/no2_01_analyze.R
# and subsequent numbered scripts with the archived inst/extdata inputs.
# This reconstruction has NOT been verified against the archived files.
# Run from inst/data_preparation/ (or set prep_dir explicitly).
# Outputs are deliberately separate from the archived analysis inputs.

prep_dir <- "."
source_dir <- file.path(prep_dir, "source_data")
output_dir <- file.path(prep_dir, "reconstructed")

# Original downloads; obtain the large geospatial products separately.
station_file <- file.path(source_dir, "Bericht_EU_Meta_Stationen.csv")
no2_file <- file.path(source_dir, "no2_2018.xlsx")
dem_file <- file.path(source_dir, "gt30w020n90.tif")
corine_file <- file.path(source_dir, "U2018_CLC2018_V2020_20u1.tif")
pop_file <- file.path(source_dir, "grid_2km_point.gpkg")
polygon_zip <- file.path(source_dir, "Germany_polygon.zip")
polygon_file <- file.path(source_dir, "Germany_polygon", "Germany.shp")

required <- c(station_file, no2_file, dem_file, corine_file, pop_file)
missing <- required[!file.exists(required)]
if (!file.exists(polygon_file) && !file.exists(polygon_zip)) {
  missing <- c(missing, polygon_file)
}
if (length(missing)) {
  stop("Missing source files (see README.md):\n", paste(missing, collapse = "\n"))
}

# Retain the raster package for the original projection/masking operations.
library(sf)
library(raster)
library(terra)
library(readxl)

if (!file.exists(polygon_file)) {
  unzip(polygon_zip, exdir = source_dir)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

to_epsg <- 32632
to_crs <- sp::CRS(SRS_string = "EPSG:32632")
germany <- sf::st_transform(sf::read_sf(polygon_file), to_epsg)

# 1. Original elevation and land-cover preprocessing.
dem <- raster::raster(dem_file)
dem <- raster::crop(dem, raster::extent(sf::st_transform(germany, raster::crs(dem))))
clc <- raster::raster(corine_file)
clc <- raster::crop(clc, raster::extent(sf::st_transform(germany, raster::crs(clc))), snap = "in")
# Preserve the original treatment of class 128; no new legend assumptions.
clc[clc == 128] <- NA
latitude <- raster::init(dem, "y")
longitude <- raster::init(dem, "x")
template <- raster::raster(raster::extent(germany), resolution = 2000, vals = 1)
raster::crs(template) <- to_crs

project <- function(x, method) {
  raster::projectRaster(x, to = template, method = method, alignOnly = FALSE)
}
mask_country <- function(x) raster::mask(x, as(germany, "Spatial"))
elevation <- mask_country(project(dem, "bilinear"))
# The historical workflow retained both unmasked CORINE and a masked binary
# urban layer. The later script read corine.tif directly (before masking).
corine <- project(clc, "ngb")
urban <- mask_country(corine)
urban <- raster::calc(urban, fun = function(x) ifelse(x <= 11, 1, 0))
latitude <- mask_country(project(latitude, "bilinear"))
longitude <- mask_country(project(longitude, "bilinear"))

# The historical station extraction preceded clipping negative grid elevations.
# Keep a separate copy for that extraction.
elevation_station <- elevation
elevation[elevation < 0] <- 0
urban <- raster::mask(urban, elevation)
latitude <- raster::mask(latitude, elevation)
longitude <- raster::mask(longitude, elevation)

# 2. Original station metadata and annual NO2 statistics.
stations <- read.csv(station_file, header = TRUE, sep = ";", dec = ".",
                     skip = 1, encoding = "latin-1", stringsAsFactors = FALSE)
stations <- stations[, c("station_code", "station_latitude_d", "station_longitude_d")]
names(stations)[2:3] <- c("latitude", "longitude")

# Original 2018 spreadsheet layout: six columns, with the annual mean in
# column five. Locate the first numeric annual mean as in the original code.
# Bound the search so an unexpected spreadsheet layout fails explicitly.
dat <- NULL
for (skip in 30:150) {
  tmp <- as.data.frame(suppressMessages(readxl::read_excel(
    no2_file, skip = skip, col_names = FALSE,
    col_types = c(rep("text", 4), "numeric", "numeric"))))
  if (nrow(tmp) > 0L && !is.na(tmp[1, 5])) {
    dat <- tmp
    break
  }
}
if (is.null(dat)) stop("Could not locate annual statistics; inspect spreadsheet layout.")
names(dat) <- c("station_code", "station_name", "station_environment",
                "station_type", "annual_mean", "n_exceedance")
dat$station_code <- gsub("'", "", dat$station_code, fixed = TRUE)
dat <- merge(dat, stations, by = "station_code", all.x = TRUE)
dat <- dat[!is.na(dat$longitude) & !is.na(dat$latitude), ]
d <- sf::st_as_sf(dat, coords = c("longitude", "latitude"), crs = 4326, remove = FALSE)
d <- sf::st_transform(d, to_epsg)
d$elevation <- raster::extract(elevation_station, as(d, "Spatial"))
d$urban <- raster::extract(urban, as(d, "Spatial"))
d <- d[, c("station_code", "station_name", "annual_mean", "latitude",
           "longitude", "elevation", "urban")]

# 3. Population: original GISCO point-grid rasterization, no division by area.
pop_points <- sf::st_transform(sf::st_read(pop_file, quiet = TRUE), to_epsg)
population <- terra::rasterize(terra::vect(pop_points), terra::rast(elevation),
                               field = "TOT_P_2018")
names(population) <- "population"
# No additional national mask is applied here: the original rasterize call
# used the elevation raster as geometry, not as a mask.

grid <- c(terra::rast(elevation), terra::rast(urban), terra::rast(corine),
          population, terra::rast(latitude), terra::rast(longitude))
names(grid) <- c("elevation", "urban", "corine", "population", "latitude", "longitude")
d$population <- terra::extract(grid[["population"]], terra::vect(d))$population
d$corine <- terra::extract(grid[["corine"]], terra::vect(d), method = "simple")$corine

# 4. Export reconstructed inputs, never overwrite the manuscript inputs.
sf::st_write(d, file.path(output_dir, "no2_2018.gpkg"), delete_layer = TRUE, quiet = TRUE)
terra::writeRaster(grid, file.path(output_dir, "no2_grids.tif"), overwrite = TRUE)
message("Reconstructed station rows: ", nrow(d))
message("Compare these outputs with inst/extdata before using them.")
# TRI, TPI, local population smoothing, distance to coast and complete-case
# filtering are performed separately by prepare_no2_case_study() in R/.
