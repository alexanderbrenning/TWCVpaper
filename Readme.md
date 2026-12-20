# Aligning validation with deployment: Target-oriented weighting of spatial cross-validation

This repository provides code and data accompanying the paper on Target-Weighted Cross-Validation (TWCV) for deployment-oriented performance estimation in spatial prediction, which is currently under review.

> Brenning, A., & Suesse, T. (2026). *Aligning validation with deployment: Target-oriented weighting of spatial cross-validation*. arXiv preprint. [https://arxiv.org/abs/2603.29981](https://arxiv.org/abs/2603.29981)


The repo includes:

* Core functions for TWCV based on calibration weighting (raking), and importance-weighted cross-validation (IWCV) for comparison
* Generic cross-validation engines (random CV, spatial CV, target-buffered LOO, kNNDM) as validation task generators
* Simulation framework for controlled experiments using clustered, preferential, and random samples as training data
* Full case-study workflow for air quality (NO₂) mapping in Germany
* Ecologically motivated simulation study based on Milà et al. (2022)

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
- **Population:** JRC-GEOSTAT 2018 population estimates, distributed through [Eurostat/GISCO](https://ec.europa.eu/eurostat/web/gisco/geodata/grids) (2 km reference grid, attribute `TOT_P_2018`). See the provider's documentation for the applicable conditions of use.
- **Land cover and distance to coast:** [CORINE Land Cover 2018](https://doi.org/10.2909/960998c1-1870-4e82-8051-6485205ebbac), version V2020_20u1, 100 m raster, Copernicus/EEA, CC-BY 4.0. Land-cover information is used to derive coastal proximity. The archived datasets also contain auxiliary land-cover variables not used in the analyses.
- **National boundary:** A generalized polygon of Germany, originating from the [Thematic Mapping World Borders Dataset](https://thematicmapping.org/downloads/world_borders.php), was used to define the initial prediction grid and spatial mask. The spatial mask is preserved in the archived raster dataset.

The prediction models use elevation, distance to coast, locally smoothed population counts, topographic ruggedness index (TRI) and topographic position index (TPI). Derived predictors are calculated from the archived raster layers by `prepare_no2_case_study()` in [`R/no2_data_models.R`](R/no2_data_models.R), which also extracts the derived predictors at monitoring locations and removes incomplete cases. See the accompanying paper, Supplement and data preparation README for further details.

## Reproducing the analyses

Run from the repository root in R, using the dependencies in `DESCRIPTION` and the recorded computational environment. The general-purpose implementation [sperrorest 4](https://github.com/alexanderbrenning/sperrorest) is separate and is not required for reproduction.

### From scratch (computationally expensive)

Use a fresh checkout with no existing result directories. The geostatistical and virtual-species drivers skip existing outputs; the NO₂ driver can overwrite results. Do not mix historical and newly generated results. The corrected HRK implementation is in `R/models_simstudy.R`; the historical repair and publication scripts are not part of this workflow.

```r
source("inst/scripts/sim_01_simulate.R")
source("inst/scripts/sim_02_analyze.R")
source("inst/scripts/vs_01_simulate_and_analyze.R")
source("inst/scripts/no2_01_analyze.R")
```

The geostatistical study uses 600 datasets, two models and ten PSOCK workers by default. Scenario seeds and CV seeds are set in the scripts; virtual-species and NO₂ analyses do not explicitly set a fixed top-level seed in the supplied drivers. Exact stochastic reproduction therefore requires the archived realized results, not merely rerunning the drivers. Do not invent a historical seed. The current environment snapshot does not establish historical package versions. The target-buffered LOO generators use 1,000, 823–1,000 and 10,000 fits per model/sample in the geostatistical, virtual-species and NO₂ studies respectively. Runtime and disk requirements depend strongly on hardware; intermediate files may be large.

### Regenerate all figures from saved results

These commands do not rerun the main study analyses. The illustrative map scripts may fit models for their selected examples. Run aggregation and audits in this order; skip aggregation only when its final outputs are already present.

```r
source("inst/scripts/sim_03_aggregate.R")
source("inst/scripts/vs_02_aggregate_results.R")
source("inst/scripts/no2_02_aggregate.R")
source("inst/scripts/sim_04a_plot_map.R")
source("inst/scripts/sim_04b_plot_results.R")
source("inst/scripts/sim_04c_plot_all_results.R")
source("inst/scripts/sim_04d_plot_weights.R")
source("inst/scripts/vs_03a_plot_map.R")
source("inst/scripts/vs_03b_plot_error.R")
source("inst/scripts/vs_03c_plot_weights.R")
source("inst/scripts/no2_03a_plot_map.R")
source("inst/scripts/no2_03b_plot_error_and_distribution.R")
source("inst/scripts/no2_03c_plot_weights.R")
source("inst/scripts/no2_03d_plot_semivariograms.R")
source("inst/scripts/no2_03e_plot_task_distributions_marginal.R")
source("inst/scripts/no2_03f_plot_weight_population_scatter.R")
source("inst/scripts/diagnostics/audit_saved_validation.R")
source("inst/scripts/diagnostics/audit_shrinkage_coverage.R")
source("inst/scripts/publication/plot_publication_diagnostics.R")
source("inst/scripts/diagnostics/check_final_results.R")
```

Native figure directories are `sim_figures/`, `vs_figures/`, `no2_figures/` and `figures/`. Detailed diagnostics remain in `validation_audit/`. The exact publication figure inventory is in `inst/scripts/diagnostics/publication_figures.txt`. For compact diagnostic plots alone, use the publication script with the archived audit CSVs; no model fits or audit reruns are needed.

### Computational environment and archive

```r
source("inst/scripts/diagnostics/record_environment.R")
# Optional, if renv is installed and this is the actual analysis environment:
source("inst/scripts/diagnostics/snapshot_environment.R")
```

Review the lockfile before release: the snapshot includes all installed packages, potentially including unrelated packages. It describes the current library only. Retain the final input checksums, environment records, numerical summaries and audit CSVs. Archive the final realized simulation and analysis RDS files separately if size prevents including them in the source-code archive. Preserve `sim_simulations`, `sim_analysis`, `vs_results`, `no2_results` and `no2_analysis` for this purpose. See `inst/scripts/diagnostics/cleanup_manifest.md` for local cleanup and archive guidance. Do not delete the original RK backup before checking the final results and saving an independent backup.

### Virtual-species provenance

The benchmark is Milà et al. (2022), https://doi.org/10.1111/2041-210X.13851; original code and simulation data: https://doi.org/10.5281/zenodo.6366985. The adapted input is `inst/extdata/species_vdata.gpkg`. Verify the licence of the underlying bioclimatic data before redistributing this derived dataset; archive availability alone does not establish redistribution permission.
