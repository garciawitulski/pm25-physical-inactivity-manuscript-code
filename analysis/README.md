# Analysis for the revised IJE manuscript

This folder contains the analysis code for *Long-term exposure to fine particulate matter and physical inactivity: an instrumental-variable analysis of 154 countries*, revised for the International Journal of Epidemiology.

The tables below link the manuscript and supplementary results to their scripts. For inputs, path settings and execution instructions, see [Reproducing the analyses](REPRODUCING.md). The [code directory guide](code/README.md) describes the shared configuration and analysis folders.

The scripts were run on Windows. Their project root is `analysis/`, and their paths do not refer to folders on the authors' computers. Table and figure scripts are grouped under `manuscript_IJE/submitted/` and `manuscript_IJE/revised/`; each group writes its outputs within that directory. The repository's top-level `R/` folder contains the earlier figure code, including the scripts now used for Supplementary Figures S3 and S8.

## Inputs

The repository includes processed inputs, but it does not contain every raw or intermediate file needed to rebuild the analysis. Read the [input requirements](REPRODUCING.md#inputs) before starting. In particular:

- The main estimation do-file rebuilds the panel before estimating the models. Using the supplied panel requires the steps described under [Main estimates](REPRODUCING.md#2-main-estimates).
- The sector-instrument do-file overwrites the main panel and several tables. Run it in a separate copy of the analysis folder or restore those files afterwards.
- `code/99_run_all/run_all.R` belongs to an earlier version and calls scripts that are not in this repository. Follow the [current run order](REPRODUCING.md#run-order) instead.

## Map from results to scripts

| Result | Script(s) | Software |
|---|---|---|
| Imported-pollution index (main instrument, from foreign emissions, distance and monthly wind direction) and the directional instrument | `IV_processed_shifts_with wind.R` | R |
| Sector-specific imported-pollution indices | `IV_processed_shifts_with wind_by sector.R` | R |
| Analysis panel; main IV, directional IV, wind-bin IV and OLS estimates; sex-specific models; first stage and diagnostics (Table 1, Panels A–B; Supplementary Tables S1, S3, S4 Panels A–B and S5) | `regression_IV_shifts_revised_with_poburb.do`, run with `code/02_regressions/01_run_benchmark_iv.do`; coefficients extracted with `code/02_regressions/02_extract_benchmark_iv_parameters.R` | Stata |
| Quadratic IV specification (Supplementary Table S4, Panel C) | `R/figure_01.R` at the repository root | R |
| Income strata and other subgroups (Table 1, Panel C; Supplementary Table S10) | `regression_IV_byincome.do`, `regression_IV_byincome_robustness.do` | Stata |
| Sector-specific instruments (Supplementary Table S7) | `regression_IV_shifts_revised_by sector.do` | Stata |
| Sensitivity analyses: region-specific year effects, country-specific trends, wind-condition controls, two-way clustering, leave-one-region-out (Table 1, Panel C; Supplementary Table S6) | `scripts/validation/iv_robustness.do`, `scripts/validation/build_iv_robustness_table.R` | Stata, R |
| Scenario PM2.5, projected inactivity, attributable deaths and productivity losses (Table 2 point estimates; Figures 1–2; Supplementary Table S11) | `code/14_histPM_PI2020_ensemble/run_all.R`; see [stage 4 of the reproduction guide](REPRODUCING.md#4-projections-and-attributable-burden) for dependencies and the supplied scenario file | R |
| Analyses added in the revision (see the next table) | `code/20_IJE_revision/` (`00_run_all.do`); outputs are described in `code/20_IJE_revision/OUTPUTS.md` | Stata |
| Manuscript tables, submitted version | `manuscript_IJE/submitted/tables/source/build_table2_burden.R`, then `manuscript_IJE/submitted/tables/source/build_tables.R`, with helper functions in `manuscript_IJE/submitted/tables/source/table_helpers.R` | R |
| Manuscript and supplementary tables, revised version | `code/20_IJE_revision/08_tables_revision.do`; see [stage 6 of the reproduction guide](REPRODUCING.md#6-revision-analyses-and-revised-tables) for the input tables and template | Stata |
| Manuscript figures | `manuscript_IJE/revised/figures/source/figure1_IJE.R`, `manuscript_IJE/revised/figures/source/figure2_IJE.R` | R |

### Revision do-files (`code/20_IJE_revision/`)

| Do-file | Analysis | Where it is reported |
|---|---|---|
| `01_build_downwind_index.do` | Upwind and downwind imported-pollution indices from the same code | Input of 02, 06 and 09 |
| `02_iv_additional_specs.do` | Country-specific trends and exclusion of Europe and Central Asia with first stage, reduced form and Anderson–Rubin confidence sets; rebuilt upwind and downwind indices; spatially correlated errors | Table 1, Panel C (country-specific trends row) and Panel D; Supplementary Table S9, Panels B and D |
| `03_survey_sensitivity.do` | Survey years per country; survey-based outcome | Supplementary Table S8; Supplementary Table S9, Panel C |
| `04_burden_revision.do` | Common-draw intervals, support of the projected exposure changes, worked example | Table 2 intervals; Supplementary Table S12; Supplementary Methods S7 (worked example) |
| `05_burden_by_age.do` | Age- and sex-specific burden | Supplementary Table S13 |
| `06_targeted_checks.do` | Main analysis without crude death rate; death rate in 2000 interacted with year; distance-weighted foreign GDP | Table 1, Panel C (three added rows); Supplementary Table S9, Panel A |
| `07_deathrate_diagnostics.do` | Within-country association of crude death rate with ageing and the instrument | Supplementary Methods S5 (text) |
| `09_trend_absorption.do` | Variation absorbed by country-specific trends; within-country correlation of the upwind and downwind indices | Supplementary Methods S5 (text) |
| `10_survey_coverage_samples.do` | Main analysis restricted to countries with at least one and with two or more survey years | Supplementary Table S9, Panel E |
| `08_tables_revision.do` | Writes the revised tables | Tables 1–2; Supplementary Tables S8, S9, S12, S13 |
| `_arset.do` | Anderson–Rubin confidence set, called by 02, 03, 06 and 10 | |

### Supplementary figures

| Supplementary figure | Script | Output file |
|---|---|---|
| S1, construction of the instrument | `manuscript_IJE/revised/supplement/figures/figure_instrument_construction.tex` (TikZ, compiled with pdfLaTeX) | `figure_instrument_construction.pdf` |
| S2, country descriptives | `scripts/figures_pm25/build_paper_final_figures.R` | `figA1_combined_descriptives` |
| S3, IV results | `R/figure_01.R` at the repository root | `figure_1_regression_models`, included in the supplement as `figS_iv_results_graphical` |
| S4, identification and robustness | `scripts/figures_pm25/build_paper_final_figures.R` | `figA2_identification_robustness` |
| S5, projections, summary and by country | `scripts/figures_pm25/build_paper_final_figures.R` | `figA4_projection_summary`, `figA4_projection_countries_1` to `_3` |
| S6, maps of deaths and productivity losses | `manuscript_IJE/revised/figures/source/figure2_IJE.R` | `figS_burden_maps_deaths_productivity` |
| S7, projection maps by sex | `scripts/figures_pm25/build_paper_final_figures.R` | `figA2_projection_maps_by_sex` |
| S8, distribution of costs | `R/figure_05.R` at the repository root | `figure_5_cost_distribution_alluvial`, included in the supplement as `figS_cost_distribution_alluvial` |

## Software
- **Stata 15 or newer**, with `ivreg2`, `ranktest`, `reghdfe`, `ftools` and `estout` from SSC.
- **R 4.6.1.** Figure packages are in the root `requirements.R`; the instrument scripts also use `sf`, `geosphere`, `data.table`, `readxl` and `ncdf4`; the packages of the projection and burden step are listed in `code/14_histPM_PI2020_ensemble/RUN_histPM_PI2020.md`; the table scripts use base R only.

## Earlier analysis files

Only `helpers_ccpi_style_burden.R` in `code/alternative_burden_ccpi_style_country_delta_pi/` is used by the current run order. The other scripts in that directory and the runner in `code/99_run_all/` are retained from earlier versions.
