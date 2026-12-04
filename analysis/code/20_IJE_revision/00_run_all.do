*==============================================================================*
* Analyses added in the revised version of the manuscript: runs every do-file
* of this folder.
* Run from the project root (analysis/):  do code/20_IJE_revision/00_run_all.do
* Outputs go to outputs/ije_revision/ (see code/20_IJE_revision/OUTPUTS.md).
*==============================================================================*
version 15.0
clear all
set more off
local d "code/20_IJE_revision"
do "`d'/01_build_downwind_index.do"
do "`d'/02_iv_additional_specs.do"
do "`d'/03_survey_sensitivity.do"
do "`d'/04_burden_revision.do"
do "`d'/05_burden_by_age.do"
do "`d'/06_targeted_checks.do"
do "`d'/07_deathrate_diagnostics.do"
do "`d'/09_trend_absorption.do"
do "`d'/10_survey_coverage_samples.do"
* tables of the revised manuscript and supplement (writes into manuscript_IJE/revised)
do "`d'/08_tables_revision.do"
