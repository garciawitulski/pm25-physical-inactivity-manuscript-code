# CHANGELOG histPM_PI2020

## What changed

### First version

This route recalculates the alternative PM-to-burden workflow with:

- `PM_base = historical 1995-2014`
- `PM_2050 = scenario mean over 2040-2059`
- `PI_base = 2020`
- no pairwise outputs

### Current version

- The contrast between the historical 1995-2014 mean and the 2040-2059 mean was replaced by a change factor aligned to 2020, `f = model mean 2040-2059 / model mean 2015-2024`.
- Projected PM2.5 in 2050 is the observed 2020 value multiplied by `f`, and the exposure change is `dD = log(f) / log(1.1)`.
- The coefficient is applied on the logit-prevalence scale, so that projected inactivity stays within [0,1].
- The additive prevalence calculation is kept as the `naive_linear` sensitivity route.

## Scripts created

- `build_histpm_model_grids.R`
- `aggregate_histpm_popweighted_regions.R`
- `build_histPM_PI2020_burden.R`
- `run_all.R`

## Inputs reused

- `CMIP6` NetCDF files under `PM2.5 projections/cmip6_raw/`, or in the folder given in the environment variable `PM25_CMIP6_DIR`
- `final_country_anio_panel.dta`
- `projection_PM25_to_PI_annexstyle.do`
- `code/00_config/pipeline_parameters.csv`
- in the companion project folder (environment variable `PM25_COMPANION_ROOT`; see the section Paths and settings of `analysis/README.md`):
  - `Population data/landscan-global-2010.tif`
  - `WB_countries_Admin0_10m/WB_countries_Admin0_10m.shp`
  - `mortality_costs_2022_2050_ppp.csv`

## Outputs generated

- `deltaPI_by_model_unit_scenario.csv`
- `deaths_by_model_unit_scenario.csv`
- `costs_by_model_unit_scenario.csv`
- `deltaPI_ensemble_summary.csv`
- `deaths_ensemble_summary.csv`
- `costs_ensemble_summary.csv`
- `global_summary_histPM_PI2020.csv`
- `regional_summary_histPM_PI2020.csv`
- `country_summary_histPM_PI2020.csv`

## Notes

- The route detects locally complete models and skips incomplete ones without stopping the full run.
- No regression is re-estimated; the coefficients are read from `code/00_config/pipeline_parameters.csv`.
- In `grid_pm_by_model.csv`, `grid_weight` (cosine of latitude) can differ in its last digit from the grid file used for the paper at |lat| 31.5, 41.5 to 44.5 and 46.5, because R's `cos` is correctly rounded and the function that wrote that file was not. Every PM2.5 column is identical, and no reported result depends on this column.
