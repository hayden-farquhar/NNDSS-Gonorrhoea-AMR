# Correction notice: jurisdiction-level AGSP data do not match the published reports

**Date:** 10 December 2026
**Applies to:** this repository (all releases v1.0.0 to v1.1.0), the Zenodo deposits (all-versions DOI 10.5281/zenodo.19903353; versions 10.5281/zenodo.19903354, 10.5281/zenodo.19903545 and 10.5281/zenodo.20301746), and the SSRN preprint (doi:10.2139/ssrn.6397618).

## What is wrong

The file `data/raw/agsp/agsp_resistance_by_jurisdiction.csv` was described as digitised from the Australian Gonococcal Surveillance Programme (AGSP) annual reports. A check against the published report tables shows that, for 2016 to 2024, many of its state and territory values do not match the source. Some jurisdiction values were estimated (for example, set to be consistent with a published national figure) rather than transcribed. This was not disclosed in the preprint or in this repository.

Summary of the check (full detail in `verification/comparison_to_agsp_reports.csv`, reproducible with `verification/compare_to_agsp_reports.py`). The comparison covers the six jurisdictions reported as single rows in the source tables (ACT, NSW, QLD, SA, TAS, VIC), plus whole-jurisdiction values for all eight where the source gives them:

| Measure | Years checked | Jurisdiction values matching the source |
|---|---|---|
| Azithromycin resistance (%) | 2014 to 2015 | 12 of 12 |
| Azithromycin resistance (%) | 2016 to 2024 | 9 of 54 |
| Ceftriaxone MIC ≥0.06/0.064 mg/L (%) | 2014 to 2015 | 12 of 12 |
| Ceftriaxone MIC ≥0.06/0.064 mg/L (%) | 2016 to 2021 | 10 of 36 |
| Isolates tested (n) | 2023 to 2024 | 0 of 16 |
| NNDSS notifications (n) | 2023 to 2024 | 0 of 16 |
| Ceftriaxone MIC ≥0.125 mg/L (n) | 2023 to 2024 | 6 of 16 (five of the six matches are jurisdictions with zero isolates) |

Examples: in 2024 the source reports 3,684 isolates tested in New South Wales and 3,247 in Victoria (repository: 3,285 and 3,580); 44,554 gonorrhoea notifications nationally (repository total: 35,465); and 18 isolates with ceftriaxone MIC ≥0.125 mg/L in Victoria (repository: 32). National totals of isolates tested were taken correctly from the reports, but their distribution across jurisdictions was not.

Values for 2010 to 2013 and ciprofloxacin values for all years have not yet been re-checked and should be treated with the same caution.

## Consequences

Every model in this repository uses the affected jurisdiction-year data. The results reported in the preprint and in earlier versions of this README should not be relied upon. This includes the forecast exceedance probabilities, the jurisdiction relative risks, the cross-drug spatial correlation, the changepoint results, the surveillance-intensity adjustment and the decision-analytic comparison.

The published source data also describe a different recent trajectory from the one modelled here. On a consistent threshold (ceftriaxone MIC ≥0.064 mg/L), the national proportion was 5.56% in 2022, 3.51% in 2023 and 2.80% in 2024 (AGSP 2024 report, Table 5), and 3.4% in 2025 (AGSP 2025 report). In 2025, 0.73% of isolates had MIC ≥0.125 mg/L, the highest proportion the AGSP has reported.

## What has been done

- The original files are retained unchanged so that the record of what was analysed remains inspectable.
- This notice, a banner in `README.md`, and the verification script and table have been added.
- The SSRN preprint is being updated with a corresponding notice.

The analysis has not been re-run on corrected data. Anyone wishing to use AGSP jurisdiction-level data should take it directly from the AGSP annual reports in *Communicable Diseases Intelligence* (https://ojs.cdi.cdc.gov.au/index.php/cdi/catalog/category/Gonococcal_AGSP_annual_reports). The 2025 report (doi:10.33321/cdi.2026.50.057) gives a consistent-threshold jurisdiction series for 2014 to 2025.

## Sources used for the check

- Lahra MM, van Hal SJ, Hogan TR, for the National Neisseria Network. Australian Gonococcal Surveillance Programme Annual Report, 2023. *Commun Dis Intell (2018)* 2025;49. doi:10.33321/cdi.2025.49.007
- Lahra MM, Hurley SM, van Hal SJ, Hogan TR, for the National Neisseria Network. Australian Gonococcal Surveillance Programme Annual Report, 2024. *Commun Dis Intell (2018)* 2025;49. doi:10.33321/cdi.2025.49.056
- Hogan TR, Lahra MM, for the National Neisseria Network. Australian Gonococcal Surveillance Programme Annual Report, 2025. *Commun Dis Intell (2018)* 2026;50. doi:10.33321/cdi.2026.50.057

Contact: Hayden Farquhar (ORCID 0009-0002-6226-440X).
