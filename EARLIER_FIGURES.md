# Figures of the earlier manuscript

These scripts reproduce the five main figures of *Impacts of long-term PM2.5 exposure on physical inactivity: quasi-experimental evidence and projected cobenefits of cleaner air pathways*. For the revised IJE manuscript, use the [analysis guide](analysis/README.md).

## Figure map

The numbers in this table refer to the earlier manuscript.

| Figure | Script | Output stem |
|---|---|---|
| Figure 1 | [`R/figure_01.R`](R/figure_01.R) | `figure_1_regression_models` |
| Figure 2 | [`R/figures_02_04.R`](R/figures_02_04.R) | `figM2_exposure_pi_projection` |
| Figure 3 | [`R/figures_02_04.R`](R/figures_02_04.R) | `figM3_projection_burden_maps` |
| Figure 4 | [`R/figures_02_04.R`](R/figures_02_04.R) | `figT1_burden_by_region` |
| Figure 5 | [`R/figure_05.R`](R/figure_05.R) | `figure_5_cost_distribution_alluvial` |

Figures 1 and 5 are also used as Supplementary Figures S3 and S8, respectively, in the IJE version.

## Run

The code was validated with R 4.6.1. From the repository root, run the following in PowerShell or Bash:

```sh
Rscript requirements.R
Rscript run_all.R
```

The first command installs the required CRAN packages. The second checks the required inputs and runs the figure scripts.

The runner reads from `data/` by default. To use another copy of the inputs, set the optional `PM25_DATA_ROOT` environment variable to that folder. Keep the relative paths shown in the [data inventory](data/README.md).

All figures are written to `outputs/` as PDF and PNG files. Figures 1 and 5 are also written as TIFF files.
