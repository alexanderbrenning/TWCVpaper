# Historical data preparation: German NO₂ case study (2018)

This directory documents the upstream data products and geospatial preprocessing used to assemble the input datasets for the NO₂ case study. The original observation and station metadata files are retained alongside a reconstructed preprocessing script.

## Reproducing the manuscript

**Running the historical preprocessing script is not required.** The exact analysis-ready inputs used for the case study are provided in [`../extdata/`](../extdata/): `no2_2018.gpkg` and `no2_grids.tif`. From the repository root, execute `inst/scripts/no2_01_analyze.R` and the subsequent numbered `no2_` scripts in order. The package function `prepare_no2_case_study()` calculates the additional predictors, extracts them at observation locations and removes incomplete cases.

## Source data inventory

| Product | Filename / version | Access and attribution |
| --- | --- | --- |
| Annual NO₂ station statistics, 2018 | `no2_2018.xlsx` | Umweltbundesamt (UBA); original historical spreadsheet in `source_data/`. [Current annual statistics CSV](https://luftdaten.umweltbundesamt.de/api-proxy/annualbalances/csv?component=5&year=2018&lang=de). DL-DE-BY 2.0. |
| Monitoring station metadata | `Bericht_EU_Meta_Stationen.csv` | UBA; original historical export in `source_data/`, downloaded 2018-12-10. [Historical portal](https://www.env-it.de/stationen/public/downloadRequest.do). DL-DE-BY 2.0. |
| Elevation | GTOPO30, `gt30w020n90.tif` | USGS EROS, [data release](https://doi.org/10.5066/F7DF6PQS). Public domain. |
| Land cover | CORINE Land Cover 2018, 100 m raster, V2020_20u1, `U2018_CLC2018_V2020_20u1.tif` | Copernicus/EEA, [data product](https://doi.org/10.2909/960998c1-1870-8051-6485205ebbac). CC BY 4.0. |
| Population | GISCO 2 km point grid, `grid_2km_point.gpkg`, attribute `TOT_P_2018` | European Commission / Eurostat / GISCO, JRC-GEOSTAT 2018. [Grid products and access](https://ec.europa.eu/eurostat/web/gisco/geodata/grids). Consult provider terms of use. |

Eurostat is not responsible for the transformations applied to the original population data or for the resulting derived datasets.

The large upstream geospatial products are not redistributed here. The archived raster stack preserves the processed layers used in the analyses. The current UBA CSV is an alternative access route, not a replacement for the historical spreadsheet; its station coverage and values have not been independently reconciled with the archived dataset.

## Running the reconstructed preprocessing script (optional)

Place the original files listed above in `source_data/` (or adjust their paths at the top of the script). The boundary can be supplied as the ZIP or the extracted shapefile with its companion files. Install the R packages `sf`, `sp`, `raster`, `terra` and `readxl`. From this directory run:

```r
source("prepare_no2_data.R")
```

The script writes to `reconstructed/`, not to `inst/extdata/`. It documents the following operations:

1. Transform the Germany polygon to WGS 84 / UTM zone 32N (EPSG:32632) and create a 2 km grid from its extent.
2. Crop and resample GTOPO30 and CORINE using bilinear and nearest-neighbour interpolation, respectively. Mask the elevation and auxiliary coordinate/urban layers to the country boundary. Retain the resampled CORINE layer, recode the auxiliary urban indicator, and clip negative grid elevations to zero.
3. Read annual NO₂ statistics and station coordinates, join by station code, project the stations, and extract elevation and urban values.
4. Transform GISCO grid centre points to the target CRS and rasterize the 2018 population counts onto the same grid, without converting counts to inhabitants per square kilometre. Extract population and CORINE values at stations.
5. Export the point dataset and raster stack.

## Scope and limitations

The script is a consolidation of historical preprocessing code originally written for multiple pollutants and years, plus a later population-data augmentation script. It has not been executed against all original downloads or verified to reproduce the archived datasets exactly. The spreadsheet layout, grid geometry, raster reprojection and masking details, and intermediate file history may affect exact equivalence. In particular, the later augmentation code relied on existing intermediate rasters, and their exact history is not fully established. The reconstructed workflow retains the unmasked resampled CORINE layer as suggested by the historical code; this has not been checked against the archive. Missing station coordinates are excluded; the reconstruction explicitly checks both latitude and longitude rather than longitude alone.

Additional model predictors (TRI, TPI, local population smoothing and raster-based coastal proximity) are calculated by `prepare_no2_case_study()` in the published analysis code, not by this historical script. The binary urban indicator and geographic-coordinate rasters are auxiliary layers, not direct predictors. The exact numerical inputs to the scientific analyses are the archived files in `inst/extdata/`, which should not be replaced with reconstructed outputs without verification.
