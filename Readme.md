# Target-Weighted Cross-Validation (TWCV) Paper

This repository provides code and data accompanying the paper on Target-Weighted Cross-Validation (TWCV) for deployment-oriented performance estimation in spatial prediction, which is currently under review.

> Brenning, A., & Suesse, T. (2026). *Aligning validation with deployment in spatial prediction: Target-weighted cross-validation*. arXiv preprint. [https://arxiv.org/abs/2603.29981](https://arxiv.org/abs/2603.29981)


The repo includes:

* Core functions for TWCV based on calibration weighting (raking), and importance-weighted cross-validation (IWCV) for comparison
* Generic cross-validation engines (random CV, spatial CV, buffered LOO, kNNDM) as validation task generators
* Simulation framework for controlled experiments using clustered, preferential, and random samples as training data
* Full case-study workflow for air quality (NO₂) mapping in Germany
* Ecologically motivated simulation study based on Milà et al. (2024)

The implementation follows a modular design separating **task generation**, **task descriptors**, and **risk estimation**, enabling flexible evaluation under dataset shift. 

## Data availability

The input data required to reproduce the analyses are included in [`inst/extdata/`](inst/extdata/). For the German NO₂ case study, this directory contains the exact spatial input datasets used in the analyses:

- [`no2_2018.gpkg`](inst/extdata/no2_2018.gpkg): annual mean NO₂ concentrations and monitoring station locations, with auxiliary attributes.
- [`no2_grids.tif`](inst/extdata/no2_grids.tif): raster layers on the nationwide 2 km prediction grid.

The simulation experiments generate synthetic data using the corresponding R scripts, with any required external inputs provided in the repository.

The original downloaded NO₂ statistics (`no2_2018.xlsx`) and station metadata (`Bericht_EU_Meta_Stationen.csv`) are provided in [`inst/data_preparation/source_data/`](inst/data_preparation/source_data/). The [`data preparation README`](inst/data_preparation/README.md) documents the upstream geospatial data products and their download locations. A [reconstructed historical preprocessing script](inst/data_preparation/prepare_no2_data.R) documents how the spatial input datasets were assembled. Larger third-party geospatial datasets are referenced rather than redistributed in their entirety.

Reconstructing the historical preprocessing is optional and requires additional downloads; exact numerical equivalence with the archived spatial inputs has not been tested. **No additional data downloads or historical preprocessing are required to reproduce the analyses presented in the paper.**

## Data sources and licences of air quality case study

- **NO₂ monitoring data:** Umweltbundesamt (UBA), DL-DE-BY 2.0. Annual mean concentrations for 2018; the original spreadsheet is archived. The annual statistics are also accessible through the [current UBA API (CSV)](https://luftdaten.umweltbundesamt.de/api-proxy/annualbalances/csv?component=5&year=2018&lang=de).
- **Monitoring station coordinates:** Umweltbundesamt, DL-DE-BY 2.0. Original metadata downloaded on 10 December 2018 from the [UBA station metadata database](https://www.env-it.de/stationen/public/downloadRequest.do).
- **Elevation:** [GTOPO30](https://doi.org/10.5066/F7DF6PQS), USGS EROS, public domain. The tile used was W020N90 (local filename `gt30w020n90.tif`).
- **Population:** JRC-GEOSTAT 2018, European Commission (JRC, DG REGIO and Eurostat/GISCO), subject to the European Commission's data reuse policy (Commission Decision 2011/833/EU). Source acknowledged; spatially processed by the authors.
- **Land cover and distance to coast:** [CORINE Land Cover 2018](https://doi.org/10.2909/960998c1-1870-4e82-8051-6485205ebbac), version V2020_20u1, 100 m raster, Copernicus/EEA, CC-BY 4.0. Land-cover information is used to derive coastal proximity. The archived datasets also contain auxiliary land-cover variables not used in the analyses.
- **National boundary:** A generalized polygon of Germany, originating from the [Thematic Mapping World Borders Dataset](https://thematicmapping.org/downloads/world_borders.php), was used to define the initial prediction grid and spatial mask. The spatial mask is preserved in the archived raster dataset.

The prediction models use elevation, distance to coast, locally smoothed population counts, topographic ruggedness index (TRI) and topographic position index (TPI). Derived predictors are calculated from the archived raster layers by `prepare_no2_case_study()` in [`R/no2_data_models.R`](R/no2_data_models.R), which also extracts the derived predictors at monitoring locations and removes incomplete cases. See the accompanying paper, Supplement and data preparation README for further details.

## Reproducing the analyses

The repository is organized as an R package. The supporting R functions are located in [`R/`](R/), the input data in [`inst/extdata/`](inst/extdata/), and the reproduction scripts in [`inst/scripts/`](inst/scripts/).

The scripts are grouped into three analysis workflows:

| Script prefix | Analysis |
| --- | --- |
| `sim_` | Controlled simulation experiments |
| `no2_` | German NO₂ case study |
| `vs_` | Virtual-species simulation study based on Milà et al. (2024) |

Run the scripts from the repository root directory. Within each workflow, execute the numbered scripts in ascending numerical order, starting with `01`, followed by `02`, and so on. The numbering refers to the sequence within each workflow, not across workflows. Earlier scripts may generate intermediate results required by subsequent scripts.

The analyses require R and the package dependencies declared in [`DESCRIPTION`](DESCRIPTION), including geospatial and machine-learning packages such as `sf`, `terra`, `ranger`, and `gstat`.
