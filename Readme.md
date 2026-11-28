# Target-Weighted Cross-Validation (TWCV) Paper

This repository provides code and data accompanying the paper on Target-Weighted Cross-Validation (TWCV) for deployment-oriented performance estimation in spatial prediction, which is currently under review.

> Brenning, A., & Suesse, T. (2026). *Aligning validation with deployment: Target-weighted cross-validation for spatial prediction*. arXiv preprint. [https://arxiv.org/abs/2603.29981](https://arxiv.org/abs/2603.29981)


The repo includes:

* Core functions for TWCV based on calibration weighting (raking), and importance-weighted cross-validation (IWCV) for comparison
* Generic cross-validation engines (random CV, spatial CV, buffered LOO, kNNDM) as validation task generators
* Simulation framework for controlled experiments using clustered, preferential, and random samples as training data
* Full case-study workflow for air quality (NO₂) mapping in Germany
* Ecologically motivated simulation study based on Milà et al. (2024)

The implementation follows a modular design separating **task generation**, **task descriptors**, and **risk estimation**, enabling flexible evaluation under dataset shift. 

## Data sources and licences of air quality case study

See paper for details.

- NO₂ monitoring data: Umweltbundesamt, DL-DE-BY 2.0
- Monitoring station coordinates: Umweltbundesamt (via <env-it.de>), DL-DE-BY 2.0
- GTOPO30 elevation data: USGS EROS, Public domain
- Population data: SEDAC, open data (no restrictions known)
- Distance to coast: derived from Copernicus/EEA CORINE Land Cover 2018, CC-BY 4.0


## Notes

* Results can be reproduced by running the corresponding scripts in the `inst/scripts/` directory.
* Dependencies include standard geospatial and machine-learning packages in R (e.g., `sf`, `terra`, `ranger`, `gstat`).
