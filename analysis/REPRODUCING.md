# Reproducing the analyses

This guide covers the code in `analysis/`. Unless a path is explicitly described as relative to the repository root, it is relative to this folder. The [analysis README](README.md) maps the results to their scripts. The scripts were run on Windows.

The repository provides processed data for the manuscript, but several raw and intermediate inputs are external. Check the input inventory before running a stage.

## Inputs
- **Processed analysis panel.** `data/final_country_anio_panel.dta` at the repository root is byte-identical to the panel used for the main, sensitivity and revision analyses. Those scripts read it from this folder under the name `final_country_año_panel.dta`. The main do-file checks at start-up that a file named `final_country_anio_panel.dta` exists, and the burden R scripts read a file with that name.
- **Panel of the income strata and subgroups.** `data/final_country_anio_panel_sector.dta` at the repository root is the panel written by `regression_IV_shifts_revised_by sector.do` and used for the income strata and the other subgroups (Table 1, Panel C; Supplementary Table S10). It differs from `final_country_anio_panel.dta` in the instrument `lnz_wind` and adds the wind-direction and sector instruments. `regression_IV_byincome.do` and `regression_IV_byincome_robustness.do` read it from this folder under that name.
- **Directional instrument of Model 4.** `data/outputs/shift_upwind_country_year.csv` at the repository root, the file used for the Model 4 estimates (directional shift–share instrument) in the manuscript and the supplement. The main do-file reads it from `outputs/` in this folder (see step 2 of the run order).
- **Country-scenario projection file.** `data/outputs/derived/pm25_country_scenario_figure_data.csv` at the repository root. The revision do-files and the table scripts read it from `outputs/derived/` in this folder, so copy it there.
- **Raw inputs** and their versions and providers are listed in Supplementary Table S2 of the manuscript: WHO Global Health Observatory, Atmospheric Composition Analysis Group PM2.5, LandScan, CRU TS, HTAP v3.2, ERA5, World Bank, United Nations, ILO and CMIP6 ScenarioMIP. The original datasets remain subject to their providers' access and redistribution conditions and are not distributed here.
- **Intermediate files that are not distributed.** The main do-file reads processed climate, wind and urban-population files (among them `WIND10m_mensual_pop_long.csv` and `popurb_country_year.dta`) and three files of a companion project. The burden step reads `mortality_costs_2022_2050_ppp.csv`, the country boundaries `WB_countries_Admin0_10m/WB_countries_Admin0_10m.shp` and the population raster `Population data/landscan-global-2010.tif` of that companion project, and the CMIP6 files in `PM2.5 projections/cmip6_raw/` (or in the folder given in `PM25_CMIP6_DIR`). The revision do-files read the outputs of the instrument scripts in `outputs/` (`diagnostic_wind_weights_2010_07.csv`, `emis_country_year_month_species.csv`, `wind_country_year_month.csv`, `shift_upwind_country_year_from_monthly.csv`).
- **Data used in the revision:**
  - Survey-level data of the WHO estimates: https://github.com/MLGlobalHealth/PinA (`data/pina_dataset.csv`), saved as `data_raw/PinA_Strain2024/pina_dataset.csv`.
  - WHO Global Health Observatory indicators NCD_PAA and NCD_PAC for 2020: https://ghoapi.azureedge.net/api/NCD_PAA and https://ghoapi.azureedge.net/api/NCD_PAC, flattened to `data_raw/WHO_GHO_NCD_PAA/NCD_PAA_NCD_PAC_2020_countries.csv` with columns `indicator`, `iso3`, `year`, `sex`, `agegroup`, `value`, `low`, `high`.
  - World Population Prospects 2024, deaths by single age and sex for 2050: https://population.un.org/wpp/, saved as `data_raw/WPP2024_deaths/WPP2024_DeathsBySingleAgeSex_Medium_2050_countries.csv`.
  - Country coordinates (latitude and longitude of each country) from the World Bank Admin 0 boundaries, as a Stata file `WB_countries_Admin0_10m/WB_countries_Admin0_10m.dta`, read by `01_build_downwind_index.do` and `02_iv_additional_specs.do`.
  - GDP per capita (purchasing-power parity, constant 2011 international dollars) and population by country and year (Our World in Data), in `new_controls.dta`, read by `06_targeted_checks.do`, which multiplies them to build distance-weighted foreign GDP.

## Paths and settings
- **Stata do-files.** Paths are relative to the working directory, so start Stata in this folder, or `cd` to it, before running a do-file. The main, sector and income do-files keep that folder in the local macro `PMDIR`.
- **Instrument scripts** (`IV_processed_shifts_with wind.R` and `IV_processed_shifts_with wind_by sector.R`). Paths are also relative to the working directory, so run them from this folder. They expect `WIND_ERA5.nc`, `WB_countries_Admin0_10m/WB_countries_Admin0_10m.shp` and `Population data/landscan-global-2010.tif` here and stop with a message when one of them is missing. They write the monthly wind files (`WIND10m_mensual_pop*`) here and the indices in `outputs/`. The two files are encoded in ISO-8859-1, so in a UTF-8 R session read them with `source("<script>", encoding = "latin1")`.
- **Other R scripts.** They find the project root from their own location and can be called from any folder. The exceptions are `code/02_regressions/02_extract_benchmark_iv_parameters.R` and `code/99_run_all/run_all.R`, which load `code/00_config/path_helpers.R` with a relative path and have to be run from this folder.

The locations that depend on the computer are set with environment variables. All of them are optional.

| Variable | Read by | What it sets | Default |
|---|---|---|---|
| `PM25_COMPANION_ROOT` | `regression_IV_shifts_revised_with_poburb.do` and `regression_IV_shifts_revised_by sector.do` (local macro `CLDIR`), the R scripts of the burden step and `code/00_config/path_helpers.R` | Folder of the companion project on climate change and physical inactivity, which holds inputs that are not distributed here (see Inputs) | A folder named `Climate change and Physical inactivity` next to this folder, that is, at the repository root of a clone |
| `PM25_EDGAR_DIR` | The two instrument scripts | Folder with the EDGAR/HTAP emission workbooks (`edgar_HTAPv3_1_*.xlsx`) | `data_raw/EDGAR_HTAPv3_1/` in this folder |
| `PM25_CMIP6_DIR` | `code/14_histPM_PI2020_ensemble/build_histpm_model_grids.R` | Folder with the CMIP6 NetCDF files, one subfolder per model | `PM2.5 projections/cmip6_raw/` in this folder |
| `PM25_ANALYSIS_ROOT` | `build_table2_burden.R`, `build_tables.R` and `figure1_IJE.R` | Project root from which the two table scripts read the analysis outputs and `figure1_IJE.R` reads `outputs/ije_revision/burden_commondraw_by_region.csv` | This folder, found from the location of the script |
| `PM25_DATA_ROOT` | `figure1_IJE.R` and `figure2_IJE.R` | Folder with the processed data tracked in the repository | `data/` at the repository root |
| `STATA_EXE` | `code/00_config/path_helpers.R`, for `code/99_run_all/run_all.R` | Full path of the Stata executable | `StataMP-64.exe` in `C:/Program Files/Stata18`, `Stata17`, `Stata16` or `Stata15` |

## Run order

Run these stages from `analysis/` unless stated otherwise. Some stages require files that are not distributed; their requirements are listed below and in [Inputs](#inputs).

### 1. Instruments

Run `IV_processed_shifts_with wind.R` and `IV_processed_shifts_with wind_by sector.R` from this folder. See [Paths and settings](#paths-and-settings) for their input locations and ISO-8859-1 encoding.

### 2. Main estimates

The entry point is `code/02_regressions/01_run_benchmark_iv.do`. It calls `regression_IV_shifts_revised_with_poburb.do`, which rebuilds `final_country_año_panel.dta` before estimating the models. The rebuilding block is at lines 28–283 and requires intermediate files that are not distributed, including three files in the companion project. The do-file stops if they are missing.

To estimate from the processed panel in a clone:

1. Place the supplied panel in this folder under the names described in [Inputs](#inputs).
2. Copy `data/PM25_mensual_pop_long.csv` from the repository root to this folder.
3. For the directional instrument in Model 4, copy the manuscript input `data/outputs/shift_upwind_country_year.csv` from the repository root to `outputs/shift_upwind_country_year.csv` here.
4. Skip the panel-rebuilding block, except section 2BIS (lines 129–142). That section builds the country crosswalk from `PM25_mensual_pop_long.csv`; the estimation code uses it again.
5. Continue at `use "final_country_año_panel.dta"` (line 292).

### 3. Income strata, subgroups and sensitivity analyses

The scripts are:

- `regression_IV_byincome.do`
- `regression_IV_byincome_robustness.do`
- `regression_IV_shifts_revised_by sector.do`
- `scripts/validation/iv_robustness.do`
- `scripts/validation/build_iv_robustness_table.R`

The sector do-file reads the indices produced in stage 1 from `outputs/` and the same three companion-project files used by the main do-file. It overwrites `final_country_año_panel.dta`, `Table_PM25_PI0.tex`, `Table_PM25_PI1.tex` and `Table_PM25_PI2.tex`. Run it in a separate copy of the folder or restore the panel afterwards.

The two income-stratum scripts use the panel produced by the sector do-file, under the name `final_country_anio_panel_sector.dta`. The manuscript version is supplied as `data/final_country_anio_panel_sector.dta` at the repository root; copy it to this folder.

### 4. Projections and attributable burden

Run:

```sh
Rscript code/14_histPM_PI2020_ensemble/run_all.R
```

See [the projection and burden instructions](code/14_histPM_PI2020_ensemble/RUN_histPM_PI2020.md) for inputs and dependencies.

The R scripts read the region definitions in `projection_PM25_to_PI_annexstyle.do`; they do not run the rest of that do-file. They use helpers in `code/alternative_burden_ccpi_style_country_delta_pi/` and parameters in `code/00_config/pipeline_parameters.csv`.

The tables and figures read the scenario results from `outputs/derived/pm25_country_scenario_figure_data.csv`. That file is supplied in the repository's `data/` directory. The script that assembles it from the outputs of this stage is not included.

### 5. Tables of the submitted version

Run these scripts in order:

```sh
Rscript manuscript_IJE/submitted/tables/source/build_table2_burden.R
Rscript manuscript_IJE/submitted/tables/source/build_tables.R
```

Both scripts find the analysis folder from their own location, or use the folder set in `PM25_ANALYSIS_ROOT`.

`build_table2_burden.R` reads:

- `outputs/derived/pm25_country_scenario_figure_data.csv`
- `outputs/alternative_burden_ccpi_style_histPM_PI2020/final/global_summary_histPM_PI2020.csv`, written in stage 4.

Both files are also supplied under `data/` at the repository root and can be copied here with the same relative paths. The script writes `table2_burden_full_precision.csv` and `table2_check.json` next to itself. `build_tables.R` reads the full-precision CSV from its own folder, including when `PM25_ANALYSIS_ROOT` is set.

`build_tables.R` also reads:

- The Stata batch logs `01_run_benchmark_iv.log` and `regression_IV_byincome.log`. These exist only when the do-files in stages 2 and 3 are run in batch mode from this folder.
- `coef_allmodels_pm25.csv`
- `Table_IV_sources_PI0.tex`
- `outputs/derived/iv_robustness_results.csv`

It writes LaTeX tables to `manuscript_IJE/submitted/tables/final/` and the same tables as grids of text cells in UTF-8 CSV files to `manuscript_IJE/submitted/tables/editable/`. It also writes `provenance_tables.csv` next to itself, recording the source and full-precision value of each entry.

### 6. Revision analyses and revised tables

Create `outputs/ije_revision/`, then run:

```stata
do code/20_IJE_revision/00_run_all.do
```

The last step, `08_tables_revision.do`, reads the revision outputs, `manuscript_IJE/submitted/tables/editable/Table1_IV_estimates.csv` from stage 5, and `manuscript_IJE/revised/tables/final/Table1_IV_estimates_template.tex`. It writes the revised tables under `manuscript_IJE/revised/`. See [the revision output map](code/20_IJE_revision/OUTPUTS.md) for individual do-files and outputs.

### 7. Manuscript figures

Run these scripts in order:

```sh
Rscript manuscript_IJE/revised/figures/source/figure1_IJE.R
Rscript manuscript_IJE/revised/figures/source/figure2_IJE.R
```

By default, they read processed data from the repository's `data/` directory and write to `manuscript_IJE/revised/figures/final/`. Set `PM25_DATA_ROOT` to use another data directory, or supply the data and output directories as the first and second command-line arguments.

`figure1_IJE.R` also needs `outputs/ije_revision/burden_commondraw_by_region.csv` from stage 6. It reads that file from the analysis folder, from the folder set in `PM25_ANALYSIS_ROOT`, or from a path supplied as its third argument. The script stops if the file is missing.

Run `figure1_IJE.R` first: it creates the output folder, whereas `figure2_IJE.R` does not. The second script also writes the maps for Supplementary Figure S6 to `manuscript_IJE/revised/supplement/figures/`.

## Supplementary figure inputs

The [supplementary figure map](README.md#supplementary-figures) gives the scripts and output names for S1–S8.

`scripts/figures_pm25/build_paper_final_figures.R` writes to `outputs/figures/paper_final/`. It also produces figures from earlier versions that are not included in the current paper. Its input paths are relative to `analysis/`.

Copy these supplied files from the repository's `data/` directory, keeping their relative paths:

- `Data_base.csv`
- `coef_allmodels_pm25.csv`
- `PM25_mensual_pop_long.csv`
- `outputs/derived/pm25_country_scenario_figure_data.csv`
- `outputs/alternative_burden_ccpi_style_histPM_PI2020/final/global_summary_histPM_PI2020.csv`
- `outputs/derived/msa_temperature_style_previews/world_coords.csv`
- `outputs/derived/msa_temperature_style_previews/world_attributes.csv`

The script also reads `outputs/derived/benchmark_iv_parameters.csv`, written by `code/02_regressions/02_extract_benchmark_iv_parameters.R`.

Two further inputs are not distributed: `outputs/derived/msa_style_replication/lp_sum.csv` and `outputs/shift_geometric_country_year_quadrants.csv`.
