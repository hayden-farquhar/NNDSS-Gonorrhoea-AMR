# Probabilistic Bayesian forecasts of ceftriaxone decreased susceptibility in Australian gonorrhoea: a joint multivariate BYM application with decision-analytic threshold anchoring

> **Correction notice (10 December 2026).** Many of the state and territory values in `data/raw/agsp/agsp_resistance_by_jurisdiction.csv` for 2016 to 2024 do not match the published AGSP annual report tables; some were estimated rather than transcribed. The results below and in the SSRN preprint should not be relied upon. See [CORRECTION_NOTICE.md](CORRECTION_NOTICE.md) and `verification/` for details.

Replication materials for:

> Farquhar H. Probabilistic Bayesian forecasts of ceftriaxone decreased susceptibility in Australian gonorrhoea: a joint multivariate BYM application with decision-analytic threshold anchoring. Not published in a journal. Preprint: SSRN https://doi.org/10.2139/ssrn.6397618. Code and data: Zenodo (all-versions DOI) https://doi.org/10.5281/zenodo.19903353.

## Overview

This repository contains the data, analysis scripts, and outputs for a hierarchical Bayesian analysis of ceftriaxone decreased susceptibility (DS) in *Neisseria gonorrhoeae* across Australia's 8 states and territories. The study integrates 15 years of Australian Gonococcal Surveillance Programme (AGSP) antimicrobial susceptibility data (2010–2024; 103,492 isolates) with national notification data, ABS population denominators, and Pharmaceutical Benefits Scheme (PBS) prescribing data. Analyses are implemented in R using R-INLA (integrated nested Laplace approximation) and span: Besag–York–Mollié spatio-temporal modelling, hierarchical binomial logit forecasting with random-walk temporal trend, leave-one-year-out validation, decision-analytic anchoring against cost-effectiveness thresholds, joint multivariate spatial modelling for cross-drug correlation, Bayesian changepoint detection, surveillance-intensity sensitivity, counterfactual prescribing scenarios, and international benchmarking.

## Headline findings

- **Hierarchical Bayesian forecasts (current MIC ≥0.125 mg/L definition):** Victoria's posterior 2029 probability of exceeding the WHO 5% threshold is **0.046**; New South Wales 0.029; all other jurisdictions <0.015.
- **Decision-analytic threshold convergence:** Under standard PBAC AUD 50,000/QALY assumptions, the prevalence at which adding routine gonococcal culture to NAAT in MSM screening becomes cost-effective is **P\*(DS) = 4.67%** — essentially identical to the WHO 5% policy threshold for treatment guideline revision.
- **Population-scaled headcount:** Victoria is projected to see 123 (95% CrI 7–555) ceftriaxone-DS notifications per year by 2029, and 473 (89–1,551) cumulatively over 2025–2029; NSW 107 (6–463) and 407 (77–1,327).
- **Spatial structure:** Victoria (BYM2 spatial RR 1.93, 95% CrI 1.41–2.75) and NSW (RR 1.49, 1.09–2.12) are credibly elevated; surveillance-intensity adjustment attenuates Victoria's RR by 18% (to 1.58, 1.12–2.30) but it remains credibly above the national average.
- **Cross-drug spatial correlation** between ceftriaxone DS and azithromycin resistance is ρ = 0.84 (95% CrI 0.67–0.94) — Victoria and NSW are jointly elevated for both drugs.
- **Temporal structural break:** Bayesian changepoint analysis identifies 2013 as the structural break for ceftriaxone DS in 6 of 8 jurisdictions (NSW ΔAIC = –123, Victoria –58); the 2022 MIC redefinition operates as a level shift rather than a slope change.
- **Australia's 2013 historical peak**, rescaled to the current MIC ≥0.125 mg/L definition via the redefinition coefficient, was approximately 5.8% nationally and 7.8% in Victoria and NSW — already above the WHO 5% threshold in equivalent biological terms.
- **Forecast validation:** Leave-one-year-out cross-validation (2015–2024) achieves mean CRPS 0.474, MAE 0.62 percentage points, bias +0.12 pp; 95% credible interval empirical coverage of 65% (mild interval under-dispersion documented).
- **Mechanism:** Community antibacterial prescribing (PBS J01) shows no credible association with ceftriaxone DS at any lag; counterfactual scenarios indicate small effects.
- **International context:** Australian national 2024 DS prevalence (0.51%) sits between Western sentinel programmes (England 0.066%, USA <0.1%) and high-burden Asia-Pacific countries (Cambodia 15.3%, Vietnam 26.9%).

## Repository structure

```
├── data/
│   ├── raw/                    # Source data (immutable)
│   │   ├── agsp/               # AGSP resistance data by jurisdiction-year
│   │   ├── nndss/              # Gonorrhoea notification counts
│   │   ├── abs/                # ABS Estimated Resident Population, SEIFA, etc.
│   │   ├── syphilis/           # Syphilis notification rates (Kirby Institute)
│   │   └── pbs/                # [See note below on PBS data]
│   ├── processed/              # Derived panel datasets
│   └── spatial/                # Shapefiles, adjacency matrices
├── scripts/                    # R analysis scripts
├── outputs/
│   ├── tables/                 # Model results, sensitivity analyses (CSV)
│   └── figures/                # All analytical figures (PNG / PDF)
└── README.md
```

## Scripts

Scripts are numbered approximately in execution order. All assume the working directory is the repository root.

### Data assembly and descriptive epidemiology

| Script | Description |
|--------|-------------|
| `01_data_acquisition.R` | Download ABS population data, assemble NNDSS notifications, create adjacency matrix |
| `01b_international_comparison.R` | Cross-sectional international snapshot (UKHSA GRASP, CDC GISP, WHO EGASP) |
| `02_agsp_digitisation.R` | Digitise AGSP annual report resistance data by jurisdiction and year |
| `03_panel_construction.R` | Merge all sources into unified panel (8 jurisdictions × 15 years) |
| `04_descriptive_epidemiology.R` | Notification rates, resistance trends, Moran's I, descriptive figures |
| `04b_surveillance_density.R` | AGSP/NNDSS sentinel surveillance density by jurisdiction-year |

### Spatial and joint modelling

| Script | Description |
|--------|-------------|
| `05_bym_spatiotemporal.R` | BYM2 spatio-temporal models (M1–M6) via R-INLA, model comparison |
| `05b_joint_bym.R` | Joint multivariate BYM2 for ceftriaxone DS × azithromycin R; cross-drug spatial correlation |
| `05c_mic_threshold_sensitivity.R` | Sensitivity to the 2022 MIC redefinition (pre-2022 only; no post-2022 indicator; primary) |
| `05d_changepoint.R` | Per-jurisdiction Bayesian changepoint analysis (RW1 first differences + AIC profile scan) |
| `05e_cross_sti_control.R` | BYM2 reference model adjusted for jurisdiction-level surveillance intensity |

### Forecasting

| Script | Description |
|--------|-------------|
| `06_resistance_forecasting.R` | Logistic growth bootstrap forecast (legacy comparator) |
| `06b_threshold_exceedance.R` | Baseline bootstrap exceedance probabilities (parametric bootstrap, 2000 replicates) |
| **`06c_hierarchical_forecast.R`** | **Primary forecast:** hierarchical binomial logit (random jurisdiction intercept, RW1 temporal trend, post-2022 fixed effect) |
| `06c_sensitivity_specs.R` | Forecast model-spec comparison (linear vs RW1 vs subset; WAIC) |
| `06d_forecast_backtest.R` | Out-of-sample validation (LOYO 2015–2024 + pre-2022 extrapolation backtest) |
| `06e_population_scaled.R` | Headcount-scaled forecasts (proportion × notification trajectory × population) |

### Prescribing pressure

| Script | Description |
|--------|-------------|
| `07_prescribing_pressure.R` | PBS J01 prescribing extraction; prescribing-resistance association at lags 0/1/2 |
| `07b_counterfactual_prescribing.R` | Counterfactual prescribing scenarios applied as additive logit shift to forecast posterior |

### Decision analysis and visualisation

| Script | Description |
|--------|-------------|
| `08b_combined_forest_fig4.R` | Combined forest plot showing original BYM2 RRs and surveillance-adjusted RRs |
| `08c_figures_to_tiff.R` | Convert main figures from PNG to TIFF |
| `09_decision_analytic.R` | Cost-effectiveness threshold P\*(DS); NNS; expected ineffective-empirical-ceftriaxone events |

### Auxiliary validation

| Script | Description |
|--------|-------------|
| `10_additional_validation.R` | Posterior predictive checks, residual Moran's I, additional diagnostics |
| `11_improved_cv_and_projections.R` | BYM2 leave-one-year-out CV, model-based 2025–2026 projections |
| `12_geographic_covariates.R` | Geographic covariate assembly and BYM2 covariate models, transport-weighted adjacency |
| `13_sensitivity_validation.R` | Prior sensitivity, exceedance probabilities for spatial RRs, variance decomposition, CPO/PIT, interaction types |

### Methodological extensions (added for SSTE submission, May 2026)

The following analyses were added during the SSTE pivot to deepen the methodological synthesis:

| Script | Description |
|--------|-------------|
| `05f_joint_bym_shared.R` | **Genuine joint multivariate BYM2** with shared spatial component across ceftriaxone DS and azithromycin R outcomes via R-INLA `group=drug, control.group=exchangeable`. Replaces parallel-univariate-with-post-hoc-correlation (`05b_joint_bym.R`, retained as sensitivity) as the headline cross-drug analysis. Outputs variance decomposition: 87% shared / 6.3% drug-specific each. |
| `05g_bayesian_changepoint.R` | Genuinely Bayesian changepoint analysis with discrete uniform prior on τ ∈ {2013, …, 2022}. Gibbs sampler with conjugate-normal slope updates and discrete-categorical τ update. Replaces the profile-likelihood AIC scan in `05d_changepoint.R` (retained as sensitivity). |
| `06f_pc_prior_grid.R` | PC-prior sensitivity grid (9 cells per prior × 2 priors + 3 fixed-effect prior precisions) on the hierarchical forecast. Confirms forecast 2029 P(DS > 5%) robust across plausible PC prior choices (range 0.024–0.075). |
| `06g_rw2_spline_alternatives.R` | RW2 and P-spline alternatives to the RW1 primary forecast. Key finding: RW2 (slope-extrapolating) gives VIC 2029 P(>5%) = 0.644 vs 0.046 under RW1 — load-bearing methodological-choice sensitivity reported transparently. |
| `06h_ppc.R` | Posterior predictive checks (Bayesian p-values for proportion-within-PPI, standardised deviance, MAR, max-AR, Tukey discrepancies). Mild misfit detected on dispersion-related statistics; corroborates LOYO under-dispersion finding. |
| `06i_year_specific_post2022.R` | Robustness check: year-specific post-2022 fixed effects (2022, 2023, 2024 each separately) compared to pooled post-2022 indicator. Supports the level-shift assumption. |
| `06j_popscaled_uncertainty.R` | Population-scaled forecast with full denominator uncertainty propagation via jurisdiction-specific Negative-Binomial on notifications, combined with posterior DS proportion draws. Replaces deterministic mean-denominator calculation. |
| `09b_psa_threshold.R` | Probabilistic sensitivity analysis on the decision-analytic threshold P\*(DS) with cost inputs drawn from gamma/beta priors. Produces posterior distribution of P\*; reports P(P\* < 5%) under the cost priors. |
| `check_citation_order.py` | Pre-submission gate verifying Vancouver-style sequential citation numbering (in-text order matches references list 1..N; no orphans, no missing entries). Closes a gap in standard reference-verification workflows. |

## Data sources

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
| UKHSA | GRASP report (international comparison) | [GOV.UK](https://www.gov.uk/government/publications/gonococcal-resistance-to-antimicrobials-surveillance-programme-grasp-report) |
| CDC | GISP National Profiles (international comparison) | [CDC](https://www.cdc.gov/sti-statistics/gisp-profiles) |
| WHO EGASP | Multi-country surveillance (international comparison) | Lancet Reg Health WP 2024–2025 |

### Note on PBS data

The raw AIHW PBS Excel files (`AIHW-HWE-098-PBS-ATC2-prescriptions-monthly-data.xlsx` and `AIHW-HWE-098-PBS-ATC2-prescriptions-historical-data.xlsx`) are approximately 400 MB each and exceed GitHub's file size limits. They are not included in this repository. The extracted and aggregated J01 antibacterial prescribing data used in the analysis are provided in `data/processed/pbs_j01_by_jurisdiction_year.csv`. Drug-specific dispensing at ATC Level 5 (ceftriaxone, azithromycin, ciprofloxacin, doxycycline) is not available in this extract; this is identified as priority follow-up work.

## Software requirements

- **R** ≥ 4.4.0
- **R-INLA** (Bayesian inference; primary) — [installation instructions](https://www.r-inla.org/download-install)
- R packages: `tidyverse`, `sf`, `spdep`, `patchwork`, `readxl`, `lubridate`, `png`, `tiff`

Install R-INLA:

```r
install.packages("INLA",
  repos = c(CRAN = "https://cloud.r-project.org",
            INLA = "https://inla.r-inla-download.org/R/stable"),
  dep = TRUE)
```

The hierarchical Bayesian forecast (`06c_hierarchical_forecast.R`) and joint BYM (`05b_joint_bym.R`) use `inla.posterior.sample()` with `control.compute = list(config = TRUE)` to draw posterior samples; these passages require R-INLA built with sampling support.

## Reproducing the analysis

```bash
# Clone the repository
git clone https://github.com/hayden-farquhar/NNDSS-Gonorrhoea-AMR.git
cd NNDSS-Gonorrhoea-AMR

# Run scripts in approximate order (in R)
Rscript scripts/01_data_acquisition.R
Rscript scripts/02_agsp_digitisation.R
Rscript scripts/03_panel_construction.R

# Descriptive
Rscript scripts/04_descriptive_epidemiology.R
Rscript scripts/04b_surveillance_density.R

# BYM2 spatial models
Rscript scripts/05_bym_spatiotemporal.R
Rscript scripts/05b_joint_bym.R
Rscript scripts/05c_mic_threshold_sensitivity.R
Rscript scripts/05d_changepoint.R
Rscript scripts/05e_cross_sti_control.R

# Forecasting
Rscript scripts/06_resistance_forecasting.R       # legacy bootstrap
Rscript scripts/06b_threshold_exceedance.R
Rscript scripts/06c_hierarchical_forecast.R       # primary
Rscript scripts/06c_sensitivity_specs.R
Rscript scripts/06d_forecast_backtest.R
Rscript scripts/06e_population_scaled.R

# Prescribing pressure
Rscript scripts/07_prescribing_pressure.R
Rscript scripts/07b_counterfactual_prescribing.R

# Decision analysis and figures
Rscript scripts/09_decision_analytic.R
Rscript scripts/08b_combined_forest_fig4.R

# International benchmark
Rscript scripts/01b_international_comparison.R

# Auxiliary validation
Rscript scripts/10_additional_validation.R
Rscript scripts/11_improved_cv_and_projections.R
Rscript scripts/12_geographic_covariates.R
Rscript scripts/13_sensitivity_validation.R
```

Scripts that fit BYM2 or hierarchical models require R-INLA and may take several minutes each depending on hardware. The panel dataset (`data/processed/panel_jurisdiction_year.csv`) and all output tables are provided so that individual scripts can be run independently when upstream data assembly is not needed.

## Key output tables

| File | Description |
|------|-------------|
| `model_comparison.csv` | WAIC/DIC for 6 nested BYM2 models |
| `posterior_estimates.csv` | Spatial and temporal relative risks from BYM2 reference model |
| `exceedance_probabilities.csv` | P(RR > 1.0/1.5/2.0) for spatial relative risks |
| `variance_decomposition.csv` | Spatial/temporal/interaction variance partition |
| `transport_adjacency_comparison.csv` | Geographic vs transport-weighted adjacency comparison |
| `geographic_covariate_models.csv` | WAIC and coefficients for geographic covariate models |
| `prescribing_pressure_models.csv` | PBS J01 prescribing-resistance association at lags 0/1/2 |
| `forecast_results.csv` | Legacy logistic-growth bootstrap forecast (5-year jurisdiction projections) |
| `threshold_exceedance_5pct.csv` | Bootstrap P(forecast > 3%/5%/10%) by jurisdiction-year |
| **`hierarchical_forecast_2025_2029.csv`** | **Primary hierarchical forecast** (median, 50/80/95% CrI by jurisdiction-year) |
| **`hierarchical_threshold_exceedance.csv`** | Posterior P(forecast > threshold) under hierarchical model |
| `hierarchical_sensitivity_specs.csv` | Linear vs RW1 vs subset model spec comparison |
| `forecast_backtest_metrics.csv` | LOYO + extrapolation backtest CRPS/MAE/bias/coverage |
| `forecast_backtest_loyo_predictions.csv` | LOYO held-out predictions (jurisdiction × year × posterior) |
| `population_scaled_forecasts.csv` | Headcount-scaled DS notifications by jurisdiction-year |
| `population_scaled_summary.csv` | Cumulative 2025–2029 DS notifications by jurisdiction |
| `decision_analytic_thresholds.csv` | Per-draw NNS, expected events, threshold-exceedance probabilities |
| `decision_analytic_summary.csv` | Cost-effectiveness threshold P\*(DS) and sensitivity |
| `joint_bym_jurisdiction_effects.csv` | Spatial random effects for ceftriaxone DS and azithromycin R |
| `joint_bym_correlation_posterior.csv` | Posterior cross-drug spatial correlation samples |
| `counterfactual_prescribing_forecasts.csv` | Forecasts under counterfactual prescribing scenarios A/B/C |
| `mic_redefinition_sensitivity.csv` | Forecasts under primary, pre-redefinition, and no-post-2022 specs |
| `changepoint_jurisdiction_break.csv` | Per-jurisdiction best break-point year |
| `changepoint_rw1_jumps.csv` | National RW1 first-difference posteriors |
| `surveillance_density.csv` | AGSP/NNDSS coverage by jurisdiction-year |
| `cross_sti_adjusted_models.csv` | BYM2 spatial RRs adjusted for surveillance intensity |
| `international_comparison.csv` | Cross-sectional international snapshot |
| `probabilistic_ranking.csv` | Per-jurisdiction posterior probability of being highest-DS in each forecast year |
| `probabilistic_ranking_joint.csv` | Joint probabilities (e.g., P[VIC and NSW top 2]) |

## License

This work is licensed under the MIT License. See [LICENSE](LICENSE).

## Citation

If you use these materials, please cite the preprint:

```
Farquhar H. Bayesian forecasts of ceftriaxone decreased susceptibility in
Australian gonorrhoea: 5-year jurisdiction-level projections from 15 years
of surveillance. Preprint.
Zenodo: https://doi.org/10.5281/zenodo.19903353
SSRN: https://doi.org/10.2139/ssrn.6397618
```

## Contact

Hayden Farquhar — hayden.farquhar@icloud.com
