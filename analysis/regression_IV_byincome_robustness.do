************************************************************
* Script: regression_IV_byincome_robustness.do
* Purpose:
*   - Estimate Model 5 (2SLS with lnz_wind) for PI0:
*       (1) LMIC (income3-5)
*       (2) HIC  (income1-2)
*       (3) Excluding high-PM countries (top 10% pm25_mean)
*       (4) Younger countries (low median age)
*       (5) Older countries   (high median age)
*       (6) Cooler countries  (below-median temperature)
*       (7) Hotter countries  (above-median temperature)
*   - Write a single LaTeX robustness table.
************************************************************

clear all
set more off

*-----------------------------------------------------------*
* 0. Working directory                                      *
*-----------------------------------------------------------*
* Project root: the folder from which this do-file is run (the folder
* analysis/ of the replication repository). All paths are relative to it.
local PMDIR "`c(pwd)'"
cd "`PMDIR'"

*-----------------------------------------------------------*
* 1. Load the base panel and define its structure           *
*-----------------------------------------------------------*
* Panel written by "regression_IV_shifts_revised_by sector.do" (a copy is
* tracked as data/final_country_anio_panel_sector.dta at the repository root).
use "final_country_anio_panel_sector.dta", clear

local yvar ""
capture confirm variable año
if !_rc local yvar "año"
if "`yvar'" == "" {
    capture confirm variable year
    if !_rc local yvar "year"
}
if "`yvar'" == "" {
    di as error "No se pudo identificar la variable de año en el panel base."
    exit 111
}

replace iso3 = upper(strtrim(iso3))
xtset objectid `yvar'

* Controls
local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* Scale ln(PM2.5) for a 10% increase
scalar L10 = ln(1.1)
capture drop lnpm25_10
gen lnpm25_10 = lnpm25 / L10
label var lnpm25_10 "PM2.5 (10\% increase)"

*-----------------------------------------------------------*
* 2. Income groups, high-PM and age groups                  *
*-----------------------------------------------------------*

* 2.1 Define high-PM2.5 countries using pm25_mean
bys iso3: egen pm25mean_country = mean(pm25_mean)
label var pm25mean_country "Mean PM2.5 concentration, all years"

quietly summarize pm25mean_country, detail
local cut_p90 = r(p90)
di "Percentil 90 de pm25mean_country: " `cut_p90'

gen high_pm_country = pm25mean_country >= `cut_p90'
label var high_pm_country "Country in top decile of mean PM2.5"

tab high_pm_country

* 2.2 Age groups (country mean of median age)
local medvar medianage

bys iso3: egen medage_mean = mean(`medvar')
label var medage_mean "Mean median age, all years"

* Two groups (younger half vs older half)
xtile medage_bin = medage_mean, nq(2)
label define medage2 1 "Younger countries" 2 "Older countries", replace
label values medage_bin medage2

tab medage_bin

* Save the panel in a tempfile for reuse
tempfile panel_final
save "`panel_final'", replace

*-----------------------------------------------------------*
* 3. Estimate the robustness IV models (Model 5) for PI0    *
*-----------------------------------------------------------*

use "`panel_final'", clear
xtset objectid `yvar'
eststo clear

* Check that the instrument lnz_wind exists
capture confirm variable lnz_wind
if _rc {
    di as error "lnz_wind no existe; no se puede estimar Modelo 5."
    exit 1
}

local Z5 "lnz_wind"

* Condition on _m_shift (as in the main do-file)
capture confirm variable _m_shift
if !_rc local cond_shift "_m_shift==3"
else    local cond_shift "1"

************************************************************
* 3.1 Model 1: LMIC (income3-5)                            *
************************************************************
eststo m5_LMIC_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & (income3==1 | income4==1 | income5==1), ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_LMIC = e(widstat)
estadd scalar kpF = kpF_LMIC

scalar hansen_p_LMIC = .
capture scalar hansen_p_LMIC = e(Jp)
estadd scalar hansen_p = hansen_p_LMIC

matrix E_LMIC = e(endog)
scalar endog_stat_LMIC = E_LMIC[1,1]
scalar endog_df_LMIC   = E_LMIC[1,2]
scalar endog_p_LMIC    = chi2tail(endog_df_LMIC, endog_stat_LMIC)
estadd scalar endog_p = endog_p_LMIC

estadd scalar nobs = e(N)

************************************************************
* 3.2 Model 2: HIC (income1-2)                             *
************************************************************
eststo m5_HIC_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & (income1==1 | income2==1), ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_HIC = e(widstat)
estadd scalar kpF = kpF_HIC

scalar hansen_p_HIC = .
capture scalar hansen_p_HIC = e(Jp)
estadd scalar hansen_p = hansen_p_HIC

matrix E_HIC = e(endog)
scalar endog_stat_HIC = E_HIC[1,1]
scalar endog_df_HIC   = E_HIC[1,2]
scalar endog_p_HIC    = chi2tail(endog_df_HIC, endog_stat_HIC)
estadd scalar endog_p = endog_p_HIC

estadd scalar nobs = e(N)

************************************************************
* 3.3 Model 3: Excluding high-PM                           *
************************************************************
eststo m5_exclHighPM_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & high_pm_country==0, ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_excl = e(widstat)
estadd scalar kpF = kpF_excl

scalar hansen_p_excl = .
capture scalar hansen_p_excl = e(Jp)
estadd scalar hansen_p = hansen_p_excl

matrix E_excl = e(endog)
scalar endog_stat_excl = E_excl[1,1]
scalar endog_df_excl   = E_excl[1,2]
scalar endog_p_excl    = chi2tail(endog_df_excl, endog_stat_excl)
estadd scalar endog_p = endog_p_excl

estadd scalar nobs = e(N)

************************************************************
* 3.4 Model 4: Younger countries (medage_bin==1)           *
************************************************************
eststo m5_young_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & medage_bin==1, ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_young = e(widstat)
estadd scalar kpF = kpF_young

scalar hansen_p_young = .
capture scalar hansen_p_young = e(Jp)
estadd scalar hansen_p = hansen_p_young

matrix E_young = e(endog)
scalar endog_stat_young = E_young[1,1]
scalar endog_df_young   = E_young[1,2]
scalar endog_p_young    = chi2tail(endog_df_young, endog_stat_young)
estadd scalar endog_p = endog_p_young

estadd scalar nobs = e(N)

************************************************************
* 3.5 Model 5: Older countries (medage_bin==2)             *
************************************************************
eststo m5_old_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & medage_bin==2, ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_old = e(widstat)
estadd scalar kpF = kpF_old

scalar hansen_p_old = .
capture scalar hansen_p_old = e(Jp)
estadd scalar hansen_p = hansen_p_old

matrix E_old = e(endog)
scalar endog_stat_old = E_old[1,1]
scalar endog_df_old   = E_old[1,2]
scalar endog_p_old    = chi2tail(endog_df_old, endog_stat_old)
estadd scalar endog_p = endog_p_old

estadd scalar nobs = e(N)

************************************************************
* 3.6 Model 6: Cooler countries (below-median temperature)  *
************************************************************
use "`panel_final'", clear
xtset objectid `yvar'

bys iso3: egen tmean_country = mean(tmean_weighted)
label var tmean_country "Country long-run mean temperature"

quietly summarize tmean_country, detail
local tmean_med = r(p50)
gen high_heat = (tmean_country >= `tmean_med')
label var high_heat "Country above median temperature"

eststo m5_cool_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & high_heat==0, ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_cool = e(widstat)
estadd scalar kpF = kpF_cool

matrix E_cool = e(endog)
scalar endog_stat_cool = E_cool[1,1]
scalar endog_df_cool   = E_cool[1,2]
scalar endog_p_cool    = chi2tail(endog_df_cool, endog_stat_cool)
estadd scalar endog_p = endog_p_cool

estadd scalar nobs = e(N)

************************************************************
* 3.7 Model 7: Hotter countries (above-median temperature)  *
************************************************************
eststo m5_hot_PI0: ivreg2 PI0 ///
    (lnpm25_10 = `Z5') ///
    `climate' `socioecon' i.objectid i.`yvar' ///
    if `cond_shift' & high_heat==1, ///
    partial(i.objectid i.`yvar') cluster(objectid) first ///
    endog(lnpm25_10)

scalar kpF_hot = e(widstat)
estadd scalar kpF = kpF_hot

matrix E_hot = e(endog)
scalar endog_stat_hot = E_hot[1,1]
scalar endog_df_hot   = E_hot[1,2]
scalar endog_p_hot    = chi2tail(endog_df_hot, endog_stat_hot)
estadd scalar endog_p = endog_p_hot

estadd scalar nobs = e(N)

*-----------------------------------------------------------*
* 4. Combined robustness table                               *
*-----------------------------------------------------------*
local filename_combined "Table_robustness_byincome.tex"

esttab m5_LMIC_PI0 m5_HIC_PI0 m5_exclHighPM_PI0 ///
       m5_young_PI0 m5_old_PI0 ///
       m5_cool_PI0 m5_hot_PI0 ///
    using "`filename_combined'", replace ///
    style(tex) booktabs ///
    label ///
    keep(lnpm25_10) ///
    prehead("\documentclass{article}" ///
           "\usepackage{booktabs}" ///
           "\usepackage{geometry}" ///
           "\geometry{margin=2.5cm}" ///
           "\begin{document}" ///
           "\begin{table}[htbp]" ///
           "\centering" ///
           "\caption{Robustness checks: effect of PM$_{2.5}$ on physical inactivity (PI0), Model 5}" ///
           "\begin{tabular}{lccccccc}" ///
           "\toprule" ///
           "& LMIC & HIC & Excl. high-PM & Younger & Older & Cooler & Hotter \\" ///
           "& & & & countries & countries & countries & countries \\" ///
           "\midrule") ///
    collabels(none) ///
    alignment(lccccccc) ///
    cells(b(fmt(%9.3f) star) se(fmt(%9.3f) par)) ///
    starlevels(* 0.10 ** 0.05 *** 0.01) ///
    stats(kpF nobs, ///
          fmt(%9.1f %9.0f) ///
          labels("Kleibergen-Paap F" "Observations")) ///
    prefoot("\midrule") ///
    postfoot("\bottomrule" ///
        "\end{tabular}" ///
        "\begin{minipage}{\textwidth}" ///
        "\footnotesize\textit{Notes:} All columns report 2SLS estimates of the effect of a 10\% increase in PM$_{2.5}$ on physical inactivity (PI0), " ///
        "using the preferred monthly wind-adjusted shift-share instrument. " ///
        "Columns 1--2 restrict the sample to low- and middle-income countries (World Bank income groups 3--5) and high-income countries (groups 1--2), respectively. " ///
        "Column 3 excludes countries in the top decile of long-run mean PM$_{2.5}$ concentrations. " ///
        "Columns 4--5 split the sample at the median of country-level long-run median age. " ///
        "Columns 6--7 split the sample at the median of country-level long-run mean temperature, " ///
        "testing whether the PM$_{2.5}$--inactivity relationship differs between cooler and hotter climates. " ///
        "All specifications include the full set of climate and socioeconomic controls and country and year fixed effects. " ///
        "Standard errors are clustered at the country level. *** p$<$0.01, ** p$<$0.05, * p$<$0.10." ///
        "\end{minipage}" ///
        "\end{table}" ///
        "\end{document}")

************************************************************
* End of script
************************************************************
