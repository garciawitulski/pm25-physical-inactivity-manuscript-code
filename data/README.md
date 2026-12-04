# Processed data

This folder contains the processed panels, instrument and figure inputs distributed with the code. It does not contain the upstream raw datasets.

The IJE analysis scripts use files from this folder or copies placed under `analysis/`. See the [reproduction instructions](../analysis/REPRODUCING.md) for the required names and locations, and for inputs obtained separately.

## Analysis inputs

| File | Use |
|---|---|
| `final_country_anio_panel.dta` | Main, sensitivity and revision analyses; the supplied copy of the main analysis panel |
| `final_country_anio_panel_sector.dta` | Income strata and subgroups, read by `regression_IV_byincome.do` and `regression_IV_byincome_robustness.do` |
| `outputs/shift_upwind_country_year.csv` | Directional instrument for Model 4 in the main do-file |
| `outputs/derived/pm25_country_scenario_figure_data.csv` | Processed country-scenario results used by the tables, revision analyses and figures |

The main panel and the sector panel are distinct inputs. The analysis instructions specify which one each script reads and when the main panel needs the filename `final_country_año_panel.dta`.

## Figure inputs

The figure numbers below refer to the [earlier manuscript](../EARLIER_FIGURES.md). The IJE figure scripts also use these processed inputs; their output numbering is given in the [current figure map](../analysis/README.md#supplementary-figures).

| File | Earlier-version figures |
|---|---|
| `Data_base.csv` | Figures 1–4 |
| `coef_allmodels_pm25.csv` | Figure 1 |
| `final_country_anio_panel.dta` | Figure 1 |
| `PM25_mensual_pop_long.csv` | Figures 2–4 |
| `outputs/derived/pm25_country_scenario_figure_data.csv` | Figures 2–5 |
| `outputs/derived/msa_temperature_style_previews/world_coords.csv` | Figure 3 |
| `outputs/derived/msa_temperature_style_previews/world_attributes.csv` | Figure 3 |
| `outputs/alternative_burden_ccpi_style_histPM_PI2020/final/global_summary_histPM_PI2020.csv` | Figure 2 |

Run `Rscript run_all.R` from the repository root to generate the earlier-version figures. This command does not run the revised IJE analyses.
