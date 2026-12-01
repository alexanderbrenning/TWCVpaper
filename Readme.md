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

The input data required to reproduce the analyses are included in this repository in [`inst/extdata/`](inst/extdata/). In particular, this directory contains the data used in the German NO₂ case study. The simulation experiments generate synthetic data using the corresponding R scripts, with any required external inputs provided in the repository.

The data, analysis scripts and supporting R functions are distributed together. The original data sources and licences for the air quality case study are documented below and in the accompanying paper.

## Data sources and licences of air quality case study

See paper for details.

- NO₂ monitoring data: Umweltbundesamt, DL-DE-BY 2.0
- Monitoring station coordinates: Umweltbundesamt (via <env-it.de>), DL-DE-BY 2.0
- GTOPO30 elevation data: USGS EROS, Public domain
- Population data: SEDAC, open data (no restrictions known)
- Distance to coast: derived from Copernicus/EEA CORINE Land Cover 2018, CC-BY 4.0


## Reproducing the analyses

The repository is organized as an R package. The supporting R functions are located in [`R/`](R/), the input data in [`inst/extdata/`](inst/extdata/), and the reproduction scripts in [`inst/scripts/`](inst/scripts/).

The scripts are grouped into three analysis workflows:

| Script prefix | Analysis |
| --- | --- |
| `sim_` | Controlled simulation experiments |
| `no2_` | German NO₂ case study |
| `vs_` | Virtual-species simulation study based on Milà et al. (2024) |

Within each workflow, execute the numbered scripts in ascending numerical order, starting with `01`, followed by `02`, and so on. The numbering refers to the sequence within each workflow, not across workflows. Earlier scripts may generate intermediate results required by subsequent scripts.

The analyses require R and the package dependencies declared in [`DESCRIPTION`](DESCRIPTION), including geospatial and machine-learning packages such as `sf`, `terra`, `ranger`, and `gstat`.
