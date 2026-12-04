# PM2.5 exposure and physical inactivity

Code and processed data for *Long-term exposure to fine particulate matter and physical inactivity: an instrumental-variable analysis of 154 countries*, under revision at the *International Journal of Epidemiology*.

Christian García-Witulski, Mariano Rabassa, Oscar Melo, Juliana Helo Sarmiento and Valentina Strappa.

## Start here

The current analysis is in [`analysis/`](analysis/README.md). Its guide links the manuscript tables and supplementary figures to their scripts. The [reproduction instructions](analysis/REPRODUCING.md) describe the inputs, software, settings and run order.

The repository includes processed panels and figure inputs. Rebuilding the full analysis also requires external raw data and intermediate files listed in the reproduction instructions. There is no single command that rebuilds the entire revised paper from a fresh clone.

## Repository contents

| Location | Contents |
|---|---|
| [`analysis/`](analysis/README.md) | Instrument construction, estimation, sensitivity analyses, projections and attributable burden |
| [`analysis/code/20_IJE_revision/`](analysis/code/20_IJE_revision/OUTPUTS.md) | Additional analyses and tables for the revision |
| [`analysis/manuscript_IJE/revised/`](analysis/manuscript_IJE/revised/) | Figure scripts, table template and output folders for the revised manuscript |
| [`data/`](data/README.md) | Processed panels, instrument and figure inputs |
| [`R/`](R/) | Figure scripts from the earlier version; two also produce supplementary figures in the IJE version |

Generated figures, tables and logs are not tracked.

## Tables and figures of the IJE version

| Output | Code |
|---|---|
| Tables 1–2 and supplementary tables | [Analysis-to-script map](analysis/README.md#map-from-results-to-scripts) and [revision outputs](analysis/code/20_IJE_revision/OUTPUTS.md) |
| Figure 1 | [`figure1_IJE.R`](analysis/manuscript_IJE/revised/figures/source/figure1_IJE.R) |
| Figure 2 and Supplementary Figure S6 | [`figure2_IJE.R`](analysis/manuscript_IJE/revised/figures/source/figure2_IJE.R) |
| Supplementary Figures S1–S8 | [Supplementary figure map](analysis/README.md#supplementary-figures) |

The current analysis uses Stata 15 or newer and R 4.6.1. Package requirements and commands are listed in the [reproduction instructions](analysis/REPRODUCING.md).

## Figures of the earlier version

The root `run_all.R` generates the five figures of the earlier manuscript from the supplied processed data. It does not run the revised IJE analyses. See the [earlier-version figure guide](EARLIER_FIGURES.md) for the figure map and commands.

## Citation and contact

For the study, cite the manuscript listed above using its publication details when available. When referring to this code, include the repository URL and the commit used; [`CITATION.cff`](CITATION.cff) provides the code citation metadata.

Correspondence: [Christian García-Witulski](mailto:christian_garcia@uca.edu.ar).
