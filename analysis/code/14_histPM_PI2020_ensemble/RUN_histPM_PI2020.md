# RUN histPM_PI2020

## Command

From the project root (the folder `analysis/` of the repository):

```
Rscript code/14_histPM_PI2020_ensemble/run_all.R
```

## Execution order

1. `build_histpm_model_grids.R`
2. `aggregate_histpm_popweighted_regions.R`
3. `build_histPM_PI2020_burden.R`

## Dependencies

- R with `ncdf4`, `dplyr`, `readr`, `sf`, `terra`, `haven`, `tidyr`, `stringr`
- `CMIP6` NetCDF files under `PM2.5 projections/cmip6_raw/`, or in the folder given in the environment variable `PM25_CMIP6_DIR`
- LandScan population raster (`Population data/landscan-global-2010.tif`) and World Bank country boundaries (`WB_countries_Admin0_10m/WB_countries_Admin0_10m.shp`) in the companion project folder
- `mortality_costs_2022_2050_ppp.csv` in the companion project folder

The location of the companion project folder is read from the environment variable `PM25_COMPANION_ROOT`; the default is given in the section Paths and settings of `analysis/README.md`.

## Output root

- `outputs/alternative_burden_ccpi_style_histPM_PI2020/`
