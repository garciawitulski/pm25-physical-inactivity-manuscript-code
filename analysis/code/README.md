# Analysis folders

See the [results and scripts](../README.md#map-from-results-to-scripts) for the manuscript map, and [Reproducing the analyses](../REPRODUCING.md) for inputs, path settings and run order.

- `00_config/`: projection and burden parameters (`pipeline_parameters.csv`), R path helpers (`path_helpers.R`) and the Stata parameter loader (`load_pipeline_params.do`).
- `02_regressions/`: the main estimation wrapper (`01_run_benchmark_iv.do`) and the script that extracts the main IV coefficients (`02_extract_benchmark_iv_parameters.R`).
- `14_histPM_PI2020_ensemble/`: projections and attributable burden. These use observed PM2.5 and inactivity in 2020, the CMIP6 scenario change between 2015–2024 and 2040–2059, and a bounded logit projection of prevalence. Run `run_all.R`; see the [input and software requirements](14_histPM_PI2020_ensemble/RUN_histPM_PI2020.md).
- `20_IJE_revision/`: analyses and tables added in the revised manuscript. Run `00_run_all.do`; see the [output map](20_IJE_revision/OUTPUTS.md).
- `alternative_burden_ccpi_style_country_delta_pi/`: `helpers_ccpi_style_burden.R` supplies functions used by `14_histPM_PI2020_ensemble/`. Its other two scripts are not used in the current run order.
- `99_run_all/`: the runner for an earlier version. It calls scripts that are not included here; use the [current run order](../REPRODUCING.md#run-order) instead.
