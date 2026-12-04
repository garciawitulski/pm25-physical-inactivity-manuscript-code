# Folders under `analysis/code/`

`analysis/README.md` maps each result of the paper to its script and gives the run order, the inputs and the path settings. This file only lists the folders that are in the repository.

- `00_config`: parameters of the projection and burden step (`pipeline_parameters.csv`), path helpers of the R scripts (`path_helpers.R`) and a Stata program that loads the parameters (`load_pipeline_params.do`).
- `02_regressions`: wrapper that runs the main estimation do-file (`01_run_benchmark_iv.do`) and script that extracts the coefficients of the main IV model (`02_extract_benchmark_iv_parameters.R`).
- `14_histPM_PI2020_ensemble`: projections and attributable burden, from observed PM2.5 in 2020, the CMIP6 scenario change between 2015-2024 and 2040-2059, inactivity in 2020 and a bounded logit projection of prevalence (`run_all.R`; see `RUN_histPM_PI2020.md`).
- `20_IJE_revision`: analyses and tables added in the revised version of the manuscript (`00_run_all.do`; the outputs are described in `OUTPUTS.md`).
- `99_run_all`: runner of the pipeline of the earlier version of the paper, which calls scripts that are not in this repository.
- `alternative_burden_ccpi_style_country_delta_pi`: `helpers_ccpi_style_burden.R` holds the helper functions used by `14_histPM_PI2020_ensemble`; the other two scripts are not used by the run order in `analysis/README.md`.
