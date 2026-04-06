# Bayesian Spatio-Temporal Modelling of Ceftriaxone-Resistant Gonorrhoea Across Australian Jurisdictions, 2010-2024

Replication materials for:

> Farquhar H. Bayesian spatio-temporal modelling of ceftriaxone-resistant gonorrhoea across Australian jurisdictions, 2010-2024. *Preprint (SSRN)*. https://doi.org/10.2139/ssrn.6397618. Manuscript under consideration at a peer-reviewed journal.

## Overview

This repository contains the data, analysis scripts, and outputs for the first Bayesian spatio-temporal analysis of ceftriaxone decreased susceptibility (DS) in *Neisseria gonorrhoeae* across Australia's 8 states and territories. The study integrates 15 years of Australian Gonococcal Surveillance Programme (AGSP) antimicrobial susceptibility data (103,492 isolates) with national notification data using Besag-York-Mollie (BYM2) models fitted via integrated nested Laplace approximation (R-INLA).

Key findings:
- Victoria (RR 1.93, 95% CrI 1.41-2.75) and New South Wales (RR 1.49, 95% CrI 1.09-2.12) carry persistently elevated ceftriaxone DS risk
- Spatial effects account for 75% of total variance; temporal effects 9%
- Syphilis notification rate is the strongest geographic predictor of DS risk
- Community antibiotic prescribing (PBS J01) is not associated with DS risk
- Current DS prevalence (0.51% nationally, 2024) remains below the 5% WHO threshold

## Repository Structure

```
├── data/
│   ├── raw/                    # Source data (immutable)
│   │   ├── agsp/               # AGSP resistance data by jurisdiction
│   │   ├── nndss/              # Gonorrhoea notification counts
│   │   ├── abs/                # ABS Estimated Resident Population
│   │   ├── syphilis/           # Syphilis notification rates (Kirby Institute)
│   │   └── pbs/                # [See note below on PBS data]
│   ├── processed/              # Derived panel datasets
│   └── spatial/                # Shapefiles, adjacency matrices
├── scripts/                    # R analysis scripts (numbered sequentially)
├── outputs/
│   ├── tables/                 # Model results, sensitivity analyses (CSV)
│   └── figures/                # All analytical figures (PNG)
└── README.md
```

## Scripts

Scripts are numbered in execution order. All assume the working directory is the repository root.

| Script | Description |
|--------|-------------|
| `01_data_acquisition.R` | Download ABS population data, assemble NNDSS notifications, create adjacency matrix |
| `02_agsp_digitisation.R` | Digitise AGSP annual report resistance data by jurisdiction and year |
| `03_panel_construction.R` | Merge all sources into unified panel dataset (8 jurisdictions x 15 years) |
| `04_descriptive_epidemiology.R` | Notification rates, resistance trends, Moran's I, descriptive figures |
| `05_bym_spatiotemporal.R` | BYM2 spatio-temporal models (M1-M6) via R-INLA, model comparison |
| `06_resistance_forecasting.R` | Logistic growth models, 5-year jurisdiction-level forecasts |
| `07_prescribing_pressure.R` | PBS J01 prescribing extraction, prescribing-resistance association models |
| `09_sensitivity_validation.R` | Prior sensitivity, exceedance probabilities, variance decomposition, CPO/PIT, interaction types |
| `10_additional_validation.R` | Temporal cross-validation, posterior predictive checks, residual Moran's I |
| `11_improved_cv_and_projections.R` | Leave-one-year-out CV, BYM2 2025-2026 forward projections |
| `12_geographic_covariates.R` | Geographic covariate assembly and BYM2 covariate models, transport adjacency |

## Data Sources

All data used in this study are publicly available:

| Source | Description | URL |
|--------|-------------|-----|
| AGSP | Antimicrobial susceptibility data from annual reports | [Communicable Diseases Intelligence](https://www.health.gov.au/cdi) |
| NNDSS | Gonorrhoea notification counts by jurisdiction | [NNDSS](https://nndss.health.gov.au) |
| ABS | Estimated Resident Population by state/territory | [ABS](https://www.abs.gov.au) |
| ABS | SEIFA Index of Relative Socio-economic Disadvantage | [ABS 2033.0.55.001](https://www.abs.gov.au) |
| ABS | Population by Indigenous status | [ABS 3238.0](https://www.abs.gov.au) |
| ABS | Overseas Arrivals and Departures | [ABS 3401.0](https://www.abs.gov.au) |
| Kirby Institute | Syphilis notification rates by state | [Kirby Institute](https://kirby.unsw.edu.au) |
| BITRE | Domestic air passenger volumes by airport | [BITRE](https://www.bitre.gov.au) |
| AIHW | PBS prescribing data (ATC Level 2, J01) | [AIHW](https://www.aihw.gov.au/reports/medicines/pharmaceutical-benefits-scheme-pbs-prescriptions) |

### Note on PBS data

The raw AIHW PBS Excel files (`AIHW-HWE-098-PBS-ATC2-prescriptions-monthly-data.xlsx` and `AIHW-HWE-098-PBS-ATC2-prescriptions-historical-data.xlsx`) are approximately 400 MB each and exceed GitHub's file size limits. They are not included in this repository. The extracted and aggregated J01 antibacterial prescribing data used in the analysis are provided in `data/processed/pbs_j01_by_jurisdiction_year.csv`. To replicate the extraction from raw PBS files, download the ATC Level 2 files from the [AIHW PBS page](https://www.aihw.gov.au/reports/medicines/pharmaceutical-benefits-scheme-pbs-prescriptions), place them in `data/raw/pbs/`, and run `scripts/07_prescribing_pressure.R`.

## Software Requirements

- **R** >= 4.4.0
- **R-INLA** >= 25.x ([installation instructions](https://www.r-inla.org/download-install))
- R packages: `tidyverse`, `sf`, `spdep`, `patchwork`, `readxl`, `lubridate`

Install R-INLA:
```r
install.packages("INLA", repos = c(INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)
```

## Reproducing the Analysis

```bash
# Clone the repository
git clone https://github.com/hayden-farquhar/NNDSS-Gonorrhoea-AMR.git
cd NNDSS-Gonorrhoea-AMR

# Run scripts in order (in R)
Rscript scripts/01_data_acquisition.R
Rscript scripts/02_agsp_digitisation.R
Rscript scripts/03_panel_construction.R
Rscript scripts/04_descriptive_epidemiology.R
Rscript scripts/05_bym_spatiotemporal.R
Rscript scripts/06_resistance_forecasting.R
Rscript scripts/07_prescribing_pressure.R    # Requires PBS data; see note above
Rscript scripts/09_sensitivity_validation.R
Rscript scripts/10_additional_validation.R
Rscript scripts/11_improved_cv_and_projections.R
Rscript scripts/12_geographic_covariates.R
```

Scripts 05, 09-12 require R-INLA and may take several minutes each depending on hardware. The panel dataset (`data/processed/panel_jurisdiction_year.csv`) and all output tables are provided so that individual scripts can be run independently if upstream data assembly is not needed.

## Key Output Tables

| File | Description |
|------|-------------|
| `model_comparison.csv` | WAIC/DIC for 6 nested BYM2 models |
| `posterior_estimates.csv` | Spatial and temporal relative risks from reference model |
| `exceedance_probabilities.csv` | P(RR > 1.0), P(RR > 1.5), P(RR > 2.0) by jurisdiction |
| `variance_decomposition.csv` | Spatial/temporal/interaction variance partition |
| `sensitivity_prior.csv` | Jurisdiction RRs across 5 prior scenarios |
| `geographic_covariate_models.csv` | WAIC and coefficients for 9 covariate models |
| `prescribing_pressure_models.csv` | PBS J01 prescribing-resistance association models |
| `forecast_results.csv` | 5-year logistic growth forecasts by jurisdiction |

## License

This work is licensed under the MIT License. See [LICENSE](LICENSE).

## Citation

If you use these materials, please cite:

```
Farquhar H. Bayesian spatio-temporal modelling of ceftriaxone-resistant
gonorrhoea across Australian jurisdictions, 2010-2024. Preprint (SSRN).
https://doi.org/10.2139/ssrn.6397618
Manuscript under consideration at a peer-reviewed journal.
```

## Contact

Hayden Farquhar — hayden.farquhar@icloud.com
