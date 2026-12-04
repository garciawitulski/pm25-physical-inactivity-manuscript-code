/********************************************************************** 
 * MASTER SCRIPT – country-year panel with WHO bins, wind and upwind IV
 * + merge of urban population (iso3-year panel, already built)
 **********************************************************************/

version 15.0
clear all
set more off
set linesize 200
capture log close
*

* Project root: the folder from which this do-file is run (the folder
* analysis/ of the replication repository). All paths are relative to it.
local PMDIR "`c(pwd)'"
capture confirm file "`PMDIR'\final_country_anio_panel.dta"
if _rc {
    di as error "Run regression_IV_shifts_revised_with_poburb.do from the PM2.5 repo root."
    exit 601
}
cd "`PMDIR'"
* Companion project folder: it holds the processed climate, socioeconomic
* control and outcome files read in sections 3 to 5, which are not distributed
* with this repository. Set the environment variable PM25_COMPANION_ROOT to
* its location; by default it is expected next to the project root.
local CLDIR : environment PM25_COMPANION_ROOT
if "`CLDIR'" == "" local CLDIR "`PMDIR'\..\Climate change and Physical inactivity"


*====================================================================*
* A. REGION_WB → tempfile (from monthly PM2.5)
*====================================================================*

import delimited "PM25_mensual_pop_long.csv", clear
rename iso_a3 iso3
keep objectid region_wb iso3
duplicates drop
drop if missing(objectid)

tempfile regwb
save "`regwb'", replace


*====================================================================*
* 1. MONTHLY PM2.5 → WHO 2021 BINS (6)
*====================================================================*

import delimited "PM25_mensual_pop_long.csv", clear

rename (pm25_pop_weighted year iso_a3) (pm25 año iso3)
keep objectid iso3 region_wb año month pm25 

gen byte pm25_bin = .
replace pm25_bin = 1 if pm25 <= 5
replace pm25_bin = 2 if pm25 > 5  & pm25 <= 10
replace pm25_bin = 3 if pm25 > 10 & pm25 <= 15
replace pm25_bin = 4 if pm25 > 15 & pm25 <= 25
replace pm25_bin = 5 if pm25 > 25 & pm25 <= 35
replace pm25_bin = 6 if pm25 > 35

tab pm25_bin, gen(pmbin)

collapse (sum) pmbin1-pmbin6 (mean) pm25 (first) iso3, ///
    by(objectid año region_wb)

rename (pmbin1 pmbin2 pmbin3 pmbin4 pmbin5 pmbin6) ///
    (pm25_nmeses_1_le5 ///
     pm25_nmeses_2_5to10 ///
     pm25_nmeses_3_10to15 ///
     pm25_nmeses_4_15to25 ///
     pm25_nmeses_5_25to35 ///
     pm25_nmeses_6_gt35)

rename pm25 pm25_mean

tempfile pm25_bins
save "`pm25_bins'", replace


*====================================================================*
* 2. MONTHLY WIND → 90° BINS + IVs + REGION_WB × bins
*====================================================================*

import delimited "WIND10m_mensual_pop_long.csv", clear

rename (wind_spd_pop wind_dir_pop year) (wind_spd wind_dir año)
keep objectid año month wind_spd wind_dir

merge m:1 objectid using "`regwb'", nogen
drop if missing(region_wb)

gen byte wind_bin90 = floor(wind_dir/90) + 1 if !missing(wind_dir)
drop if missing(wind_bin90)

tab wind_bin90, gen(wbin)

gen byte stag_m = (wind_spd < 1) if !missing(wind_spd)

collapse (sum) wbin1-wbin4 stag_m (mean) wind_spd, ///
    by(objectid año region_wb)

rename (wbin1 wbin2 wbin3 wbin4) ///
    (wind_nmeses_1_0to90 ///
     wind_nmeses_2_90to180 ///
     wind_nmeses_3_180to270 ///
     wind_nmeses_4_270to360)

rename wind_spd   wind_spd_mean
rename stag_m     n_stag

gen p_stag   = n_stag/12
gen wdirty   = wind_nmeses_3_180to270 + wind_nmeses_4_270to360
gen p_wdirty = wdirty/12

encode region_wb, gen(regWB)
tab regWB, gen(regWB_)

forvalues k = 1/6 {
    gen i_reg`k'_bin1 = regWB_`k' * wind_nmeses_1_0to90
    gen i_reg`k'_bin2 = regWB_`k' * wind_nmeses_2_90to180
    gen i_reg`k'_bin3 = regWB_`k' * wind_nmeses_3_180to270
    gen i_reg`k'_bin4 = regWB_`k' * wind_nmeses_4_270to360
}

tempfile wind_iv
save "`wind_iv'", replace


*====================================================================*
* 2BIS. CROSSWALK objectid ↔ iso3 (to merge the country-year SHIFT)
*====================================================================*

preserve
    import delimited "PM25_mensual_pop_long.csv", clear
    rename iso_a3 iso3
    keep objectid iso3
    duplicates drop
    drop if missing(objectid) | missing(iso3)

    tempfile xwalk_iso
    save "`xwalk_iso'", replace
restore


*====================================================================*
* 2QUATER. URBAN POPULATION – iso3-year PANEL (ALREADY BUILT)
*   Place popurb_country_year.dta in the working directory (project root)
*====================================================================*

use "popurb_country_year.dta", clear
isid iso3 año
tempfile popurb
save "`popurb'", replace


*====================================================================*
* 2TER. Country-year upwind SHIFT (CSV written by "IV_processed_shifts_with wind.R")
*       → expanded to the objectid-year level with joinby
*====================================================================*

import delimited using ///
    "outputs/shift_upwind_country_year_from_monthly.csv", ///
    varnames(1) encoding("UTF-8") clear

rename year año

gen z_wind  = shift_q1 + shift_q2 + shift_q3 + shift_q4
gen lnz_wind = ln(z_wind)

keep if inrange(año, 2000, 2022)
drop if missing(iso3) | iso3=="-99"

joinby iso3 using "`xwalk_iso'"
keep if inrange(año, 2000, 2020)

isid objectid año

tempfile shift
save "`shift'", replace


*====================================================================*
* 3. ANNUAL CLIMATE
*====================================================================*

use "`CLDIR'\Climatic data\base_año_mes_merged_weighted_bins.dta", clear

capture confirm variable año
if _rc {
    capture confirm variable year
    if !_rc rename year año
}

keep if inrange(año, 2000, 2022)

tab income_grp, gen(income)

collapse (mean) tmean_weighted precipitation_weighted cld_weighted ///
                 frs_weighted vap_weighted wet_weighted income1 income2 income3 income4 income5 pop_est, ///
         by(objectid año)

tempfile climate
save "`climate'", replace


*====================================================================*
* 4. SOCIOECONOMIC CONTROLS
*====================================================================*

use "`CLDIR'\controls_with_median_age.dta", clear

capture confirm variable año
if _rc {
    capture confirm variable year
    if !_rc rename year año
}

keep if inrange(año, 2000, 2022)
keep objectid año gdppc deathr medianage

gen lnGDPpc = ln(gdppc)

tempfile controls
save "`controls'", replace


*====================================================================*
* 5. OUTCOME (PI0/PI1/PI2)
*====================================================================*

use "`CLDIR'\PI_data.dta", clear

capture confirm variable año
if _rc {
    capture confirm variable year
    if !_rc rename year año
}

collapse (mean) PI0 PI1 PI2 pm25, by(objectid año)

tempfile outcome
save "`outcome'", replace


*====================================================================*
* 6. FINAL MERGE
*====================================================================*

use "`climate'", clear

merge 1:1 objectid año using "`controls'", keep(match) nogen
merge 1:1 objectid año using "`outcome'",  keep(match) nogen
merge 1:1 objectid año using "`pm25_bins'", keep(match) nogen

drop if inlist(objectid, 25, 85, 86, 155, 158, 215)

* 6.2 Add iso3 (for reference) without expanding the panel
merge m:1 objectid using "`xwalk_iso'", gen(_m_iso)
drop if _m_iso == 2

* 6.2BIS Add urban population (pop_urb) + country by iso3-year
merge m:1 iso3 año using "`popurb'", gen(_m_popurb)
drop if _m_popurb == 2

* 6.3 Add WIND and IVs – do not expand the base panel
merge 1:1 objectid año using "`wind_iv'", gen(_m_wind)
drop if _m_wind == 2

* 6.4 Add the upwind SHIFT – do not expand the base panel
merge 1:1 objectid año using "`shift'", gen(_m_shift)
drop if _m_shift == 2

* 6.5 Cleaning
drop if missing(PI0)
drop if missing(pm25_mean)
drop if missing(gdppc) | missing(deathr)
drop if missing(tmean_weighted)

* 6.6 Log transform of PM2.5
gen lnpm25 = ln(pm25_mean)

compress
save "final_country_año_panel.dta", replace



*====================================================================*
* START FROM THE FINAL PANEL, ADD THE ANNUAL SHIFT, THEN ESTIMATE THE MODELS
*   + Table S1: First-stage regressions (IVREG2 savefirst) – PI0 only
*====================================================================*

use "final_country_año_panel.dta", clear
xtset objectid año

* Common controls
local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* PM2.5 bins (months in each WHO range)
local pm25bins  "pm25_nmeses_2_5to10 pm25_nmeses_3_10to15 pm25_nmeses_4_15to25 pm25_nmeses_5_25to35 pm25_nmeses_6_gt35"

*==============================================================*
* INSTRUMENTS (also used in Table S1)                          *
*==============================================================*
local Z3 "i_reg*_bin2 i_reg*_bin3 i_reg*_bin4 p_stag"
local Z4 "lnq1 lnq2 lnq3 lnq4"
local Z5 "lnz_wind"

*==============================================================*
* 2. ANNUAL DIRECTIONAL UPWIND SHIFT – ADD IT TO THE PANEL      *
*==============================================================*

tempfile panelbase
save "`panelbase'", replace

* Import the alternative SHIFT at the country-year level
* (written by "IV_processed_shifts_with wind.R")
import delimited using ///
    "outputs/shift_upwind_country_year.csv", ///
    varnames(1) encoding("UTF-8") clear

capture confirm variable año
if _rc {
    capture confirm variable year
    if !_rc rename year año
}

gen lnq1=ln(shift_q1)
gen lnq2=ln(shift_q2)
gen lnq3=ln(shift_q3)
gen lnq4=ln(shift_q4)

gen lnshift_dirty  = ln(shift_dirty)

* Keep the study years
keep if inrange(año, 2000, 2022)

* Drop missing iso3 or placeholder codes
drop if missing(iso3) | iso3=="-99"

* Expand from iso3-year to objectid-year using the crosswalk
joinby iso3 using "`xwalk_iso'"

* SHIFT is usually defined for 2000–2020
keep if inrange(año, 2000, 2020)

isid objectid año

tempfile shift2
save "`shift2'", replace

* Return to the base panel and attach the alternative SHIFT
use "`panelbase'", clear
merge 1:1 objectid año using "`shift2'", gen(_m_shift2)
drop if _m_shift2 == 2   // obs only in SHIFT2 (the panel must not be expanded)

drop if año>2020
drop if iso3=="-99"

xtset objectid año

*==============================================================*
* CREATE ALL TRANSFORMED VARIABLES ONCE HERE                  *
*==============================================================*

* ln PM2.5 scaled for a 10% increase
scalar L10 = ln(1.1)
gen lnpm25_10 = lnpm25 / L10

*==============================================================*
* LABELS FOR ALL VARIABLES                                    *
*==============================================================*

label var lnpm25_10             "PM2.5 (10\% increase)"

label var pm25_nmeses_2_5to10   "5–10 µg/m\$^3\$"
label var pm25_nmeses_3_10to15  "10–15 µg/m\$^3\$"
label var pm25_nmeses_4_15to25  "15–25 µg/m\$^3\$"
label var pm25_nmeses_5_25to35  "25–35 µg/m\$^3\$"
label var pm25_nmeses_6_gt35    "\$>\$35 µg/m\$^3\$"

label var tmean_weighted         "Mean temperature"
label var precipitation_weighted "Precipitation"
label var cld_weighted           "Cloud cover"
label var frs_weighted           "Frost days"
label var vap_weighted           "Vapor pressure"
label var wet_weighted           "Wet days"

label var lnGDPpc                "ln(GDP per capita)"
label var deathr                 "Death rate"

*==============================================================*
* SINGLE CONTAINER FOR THE COEFFICIENTS OF MODELS 1–5          *
*==============================================================*

tempfile coef_all
tempname mem_all

postfile `mem_all' ///
    str3  outcome ///
    str6  model ///
    str30 model_label ///
    str10 spec_type ///
    str40 term ///
    str80 term_label ///
    double beta se ll ul ///
    using "`coef_all'", replace


foreach var in PI0 PI1 PI2 {

    eststo clear

    *-----------------------------*
    * Model 1: OLS lnpm25_10      *
    *-----------------------------*
    eststo model1: reghdfe `var' lnpm25_10 ///
        `climate' `socioecon', ///
        absorb(objectid año) vce(cluster objectid)
    estadd scalar underid_p = .
    estadd scalar kpF       = .
    estadd scalar ar_p      = .
    estadd scalar hansen_p  = .
    estadd scalar endog_p   = .
    estadd scalar nclust    = e(N_clust)
    estadd scalar nobs      = e(N)

    *-----------------------------*
    * Model 2: WHO bins           *
    *-----------------------------*
    eststo model2: reghdfe `var' `pm25bins' ///
        `climate' `socioecon', ///
        absorb(objectid año) vce(cluster objectid)
    estadd scalar underid_p = .
    estadd scalar kpF       = .
    estadd scalar ar_p      = .
    estadd scalar hansen_p  = .
    estadd scalar endog_p   = .
    estadd scalar nclust    = e(N_clust)
    estadd scalar nobs      = e(N)

    *----------------------------------------------------------*
    * Store the bin coefficients of Model 2                    *
    *----------------------------------------------------------*
    quietly est restore model2
    foreach b of local pm25bins {
        capture scalar b_  = _b[`b']
        if _rc == 0 {
            scalar se_ = _se[`b']
            scalar ll_ = b_ - 1.96*se_
            scalar ul_ = b_ + 1.96*se_

            local blabel : variable label `b'
            if "`blabel'" == "" local blabel "`b'"

            post `mem_all' ///
                ("`var'") ///
                ("2") ///
                ("Model 2 bins") ///
                ("bins") ///
                ("`b'") ///
                ("`blabel'") ///
                (b_) (se_) (ll_) (ul_)
        }
    }

    *----------------------------------------*
    * Model 3: 2SLS wind (interactions)     *
    *   + store the first stage (Table S1)   *
    *----------------------------------------*
    eststo model3: ivreg2 `var' ///
        (lnpm25_10 = `Z3') ///
        `climate' `socioecon' i.objectid i.año ///
        if _m_wind==3, ///
        partial(i.objectid i.año) cluster(objectid) ///
        first savefirst savefprefix(fs3_`var'_) ///
        endog(lnpm25_10)

    scalar underid_p3 = .
    capture scalar underid_p3 = e(idp)
    estadd scalar underid_p = underid_p3

    scalar kpF3 = .
    capture scalar kpF3 = e(widstat)
    estadd scalar kpF = kpF3

    scalar ar_p3 = .
    capture scalar ar_p3 = e(arfp)
    estadd scalar ar_p = ar_p3

    scalar hansen_p3 = .
    capture scalar hansen_p3 = e(jp)
    estadd scalar hansen_p = hansen_p3

    scalar endog_p3 = .
    capture scalar endog_p3 = e(estatp)
    estadd scalar endog_p = endog_p3

    scalar nclust3 = .
    capture scalar nclust3 = e(N_clust)
    estadd scalar nclust = nclust3

    estadd scalar nobs = e(N)

    * Attach KP F and N to the stored first stage as well
    local N3 = e(N)
    estimates restore fs3_`var'_lnpm25_10
    estadd scalar kpF  = kpF3
    estadd scalar nobs = `N3'

    *----------------------------------------*
    * Model 4: 2SLS annual directional SHIFT *
    *----------------------------------------*
    eststo model4: ivreg2 `var' ///
        (lnpm25_10 = `Z4') ///
        `climate' `socioecon' i.objectid i.año ///
        if _m_shift2==3, ///
        partial(i.objectid i.año) cluster(objectid) ///
        first savefirst savefprefix(fs4_`var'_) ///
        endog(lnpm25_10)

    scalar underid_p4 = .
    capture scalar underid_p4 = e(idp)
    estadd scalar underid_p = underid_p4

    scalar kpF4 = .
    capture scalar kpF4 = e(widstat)
    estadd scalar kpF = kpF4

    scalar ar_p4 = .
    capture scalar ar_p4 = e(arfp)
    estadd scalar ar_p = ar_p4

    scalar hansen_p4 = .
    capture scalar hansen_p4 = e(jp)
    estadd scalar hansen_p = hansen_p4

    scalar endog_p4 = .
    capture scalar endog_p4 = e(estatp)
    estadd scalar endog_p = endog_p4

    scalar nclust4 = .
    capture scalar nclust4 = e(N_clust)
    estadd scalar nclust = nclust4

    estadd scalar nobs = e(N)

    local N4 = e(N)
    estimates restore fs4_`var'_lnpm25_10
    estadd scalar kpF  = kpF4
    estadd scalar nobs = `N4'

    *----------------------------------------*
    * Model 5: 2SLS monthly wind-adjusted SHIFT        *
    *----------------------------------------*
    eststo model5: ivreg2 `var' ///
        (lnpm25_10 = `Z5') ///
        `climate' `socioecon' i.objectid i.año ///
        if _m_shift==3, ///
        partial(i.objectid i.año) cluster(objectid) ///
        first savefirst savefprefix(fs5_`var'_) ///
        endog(lnpm25_10)

    scalar underid_p5 = .
    capture scalar underid_p5 = e(idp)
    estadd scalar underid_p = underid_p5

    scalar kpF5 = .
    capture scalar kpF5 = e(widstat)
    estadd scalar kpF = kpF5

    scalar ar_p5 = .
    capture scalar ar_p5 = e(arfp)
    estadd scalar ar_p = ar_p5

    scalar hansen_p5 = .
    capture scalar hansen_p5 = e(jp)
    estadd scalar hansen_p = hansen_p5

    scalar endog_p5 = .
    capture scalar endog_p5 = e(estatp)
    estadd scalar endog_p = endog_p5

    scalar nclust5 = .
    capture scalar nclust5 = e(N_clust)
    estadd scalar nclust = nclust5

    estadd scalar nobs = e(N)

    local N5 = e(N)
    estimates restore fs5_`var'_lnpm25_10
    estadd scalar kpF  = kpF5
    estadd scalar nobs = `N5'

    *----------------------------------------*
    * Title and file name by outcome         *
    *----------------------------------------*
    local table_title = cond("`var'"=="PI0", "physical inactivity (both sexes)", ///
                        cond("`var'"=="PI1", "physical inactivity (men)", "physical inactivity (women)"))

    local filename = cond("`var'"=="PI0", "Table_PM25_PI0.tex", ///
                    cond("`var'"=="PI1", "Table_PM25_PI1.tex", "Table_PM25_PI2.tex"))

    *----------------------------------------------------------*
    * Main LaTeX table (model1–model5)                         *
    *   Epidemiological format: coef + [95% CI]                *
    *   Uses top-level b() and ci() for the [ll, ul] format    *
    *----------------------------------------------------------*
    esttab model1 model2 model3 model4 model5 using "`filename'", replace ///
        style(tex) booktabs ///
        label ///
        drop(_cons) ///
        b(%9.3f) ci(%9.3f) ///
        star(* 0.10 ** 0.05 *** 0.01) ///
        refcat(pm25_nmeses_2_5to10 ///
            "\$<\$5 µg/m\$^3\$ (Ref.)", nolabel) ///
        prehead("\documentclass{article}" ///
               "\usepackage{booktabs}" ///
               "\usepackage{geometry}" ///
               "\usepackage{lscape}" ///
               "\geometry{margin=2.5cm}" ///
               "\begin{document}" ///
               "\begin{landscape}" ///
               "\begin{table}[htbp]" ///
               "\centering" ///
               "\caption{Effect of PM2.5 on `table_title'}" ///
               "\setlength{\tabcolsep}{3pt}" ///
               "\renewcommand{\arraystretch}{0.90}" ///
               "\scriptsize" ///
               "\begin{tabular}{lccccc}" ///
               "\toprule" ///
               "& (1) OLS & (2) WHO-based exposure bins & (3) IV wind bins x region & (4) IV directional shift-share & (5) IV wind shift-share \\") ///
        nonumbers nomtitles compress ///
        collabels(none) ///
        alignment(lccccc) ///
        gaps ///
        stats(underid_p kpF ar_p hansen_p endog_p nclust nobs, ///
              fmt(%9.3f %9.2f %9.3f %9.3f %9.3f %9.0f %9.0f) ///
              labels("Under-ID \textit{p}-value" ///
                     "Kleibergen–Paap F" ///
                     "Anderson–Rubin \textit{p}-value" ///
                     "Hansen \textit{p}-value" ///
                     "Endogeneity \textit{p}-value" ///
                     "Clusters" ///
                     "Observations")) ///
        prefoot("\midrule" ///
                "Country FE & Yes & Yes & Yes & Yes & Yes \\" ///
                "Year FE & Yes & Yes & Yes & Yes & Yes \\" ///
                "Clustered SE & Yes & Yes & Yes & Yes & Yes \\") ///
        postfoot("\bottomrule" ///
            "\end{tabular}" ///
            "\begin{minipage}{0.96\textwidth}" ///
            "\scriptsize\textit{Notes:} Model 1: OLS with continuous log PM2.5 (scaled so the coefficient represents the change in outcome for a 10\% increase in PM2.5). " ///
            "Model 2: OLS with WHO-based PM2.5 exposure bins. " ///
            "Model 3: 2SLS using annual counts of wind-direction bins interacted with broad-region indicators, plus the annual stagnation share, as excluded instruments. " ///
            "Model 4: 2SLS using logs of four directional shift-share components built from foreign emissions allocated to geographic quadrants with distance-decay weights. " ///
            "Model 5: 2SLS using the log of a wind-adjusted imported-pollution index built from foreign emissions weighted by distance and wind alignment. " ///
            "Model 5 is the preferred specification for downstream projections and burden calculations. " ///
            "All models include country and year fixed effects. " ///
            "95\% confidence intervals in brackets. Standard errors clustered at the country level. " ///
            "*** p\$<\$0.01, ** p\$<\$0.05, * p\$<\$0.10." ///
            "\end{minipage}" ///
            "\end{table}" ///
            "\end{landscape}" ///
            "\end{document}")

    *==============================================================*
    * Store the lnpm25_10 coefficients of models 1,3,4,5           *
    *==============================================================*
    foreach m in model1 model3 model4 model5 {
        quietly est restore `m'
        capture scalar b  = _b[lnpm25_10]
        if _rc == 0 {
            scalar se = _se[lnpm25_10]
            scalar ll = b - 1.96*se
            scalar ul = b + 1.96*se

            local out = "`var'"

            local mcode  = cond("`m'"=="model1", "1", ///
                          cond("`m'"=="model3", "3", ///
                          cond("`m'"=="model4", "4", "5")))

            local mlabel = cond("`m'"=="model1", "Model 1 OLS lnpm25_10", ///
                          cond("`m'"=="model3", "Model 3 IV wind", ///
                         cond("`m'"=="model4", "Model 4 IV annual directional shift-share", ///
                                              "Model 5 IV monthly wind shift-share")))

            post `mem_all' ///
                ("`out'") ///
                ("`mcode'") ///
                ("`mlabel'") ///
                ("lnpm25_10") ///
                ("lnpm25_10") ///
                ("Per 10% increase in PM2.5") ///
                (b) (se) (ll) (ul)
        }
    }

}
* ← Closes the loop foreach var in PI0 PI1 PI2

*==============================================================*
* TABLE S1: First stages, PI0 only (3 columns)                 *
*   Epidemiological format: coef + [95% CI]                    *
*   With a LaTeX preamble so that it compiles standalone        *
*==============================================================*

esttab fs3_PI0_lnpm25_10 fs4_PI0_lnpm25_10 fs5_PI0_lnpm25_10 ///
    using "Table_S1_FirstStage_PI0.tex", replace ///
    style(tex) booktabs label ///
    keep(`Z3' `Z4' `Z5') ///
    order(`Z3' `Z4' `Z5') ///
    collabels(none) alignment(lccc) ///
    b(%9.3f) ci(%9.3f) ///
    star(* 0.10 ** 0.05 *** 0.01) ///
    mtitles("(3) IV wind bins x region" "(4) IV directional shift-share" "(5) IV wind shift-share") ///
    stats(kpF nobs, fmt(%9.2f %9.0f) ///
          labels("Kleibergen–Paap rk Wald F" "Observations")) ///
    prehead("\documentclass{article}" ///
            "\usepackage{booktabs}" ///
            "\usepackage{geometry}" ///
            "\geometry{margin=2.5cm}" ///
            "\begin{document}" ///
            "\begin{table}[htbp]" ///
            "\centering" ///
            "\caption{Table S1. First-stage regressions for IV specifications (PI0)}" ///
            "\begin{tabular}{lccc}" ///
            "\toprule") ///
    postfoot("\bottomrule" ///
             "\end{tabular}" ///
             "\begin{minipage}{\textwidth}\footnotesize" ///
             "\textit{Notes:} Dependent variable is ln(PM2.5) scaled for a 10\% increase. " ///
             "All models include country and year fixed effects, climate and socioeconomic controls. " ///
             "95\% confidence intervals in brackets. Standard errors clustered at the country level. " ///
             "*** p\$<\$0.01, ** p\$<\$0.05, * p\$<\$0.10." ///
             "\end{minipage}" ///
             "\end{table}" ///
             "\end{document}")


*==============================================================*
* CLOSE THE POSTFILE AND EXPORT A SINGLE CSV                   *
*==============================================================*

*==============================================================*
* DESCRIPTIVE STATISTICS: estimation sample for Model 5        *
*   Common sample across PI0, PI1 and PI2 (monthly wind-       *
*   adjusted shift-share IV)                                   *
*==============================================================*

capture program drop _descstats_fmt
program define _descstats_fmt, rclass
    syntax varname [if] , FMT(string)

    quietly summarize `varlist' `if', detail

    local mean : display `fmt' r(mean)
    local sd   : display `fmt' r(sd)
    local p25  : display `fmt' r(p25)
    local p50  : display `fmt' r(p50)
    local p75  : display `fmt' r(p75)

    local mean = trim("`mean'")
    local sd   = trim("`sd'")
    local p25  = trim("`p25'")
    local p50  = trim("`p50'")
    local p75  = trim("`p75'")

    return local mean "`mean'"
    return local sd   "`sd'"
    return local p25  "`p25'"
    return local p50  "`p50'"
    return local p75  "`p75'"
end

preserve
    capture mkdir "outputs"
    capture mkdir "outputs\tables"
    capture mkdir "outputs\tables\manuscript"

    gen byte sample_m5_desc = (_m_shift == 3)
    foreach v in PI0 PI1 PI2 ///
                 pm25_mean pm25_nmeses_1_le5 pm25_nmeses_2_5to10 ///
                 pm25_nmeses_3_10to15 pm25_nmeses_4_15to25 ///
                 pm25_nmeses_5_25to35 pm25_nmeses_6_gt35 ///
                 tmean_weighted precipitation_weighted cld_weighted ///
                 frs_weighted vap_weighted wet_weighted ///
                 gdppc deathr pop_urb ///
                 lnz_wind {
        replace sample_m5_desc = 0 if missing(`v')
    }

    count if sample_m5_desc
    local N_DESC : display %9.0fc r(N)
    local N_DESC = trim("`N_DESC'")

    egen tag_country_desc = tag(objectid) if sample_m5_desc
    count if tag_country_desc
    local C_DESC : display %9.0fc r(N)
    local C_DESC = trim("`C_DESC'")
    drop tag_country_desc

    quietly summarize año if sample_m5_desc, meanonly
    local YMIN : display %9.0f r(min)
    local YMAX : display %9.0f r(max)
    local YMIN = trim("`YMIN'")
    local YMAX = trim("`YMAX'")

    local DESC_TEX "outputs\tables\manuscript\Table_PM25_descriptive_stats_model5.tex"
    local DESC_TEX_FULL "outputs\tables\manuscript\Table_PM25_descriptive_stats_model5_standalone.tex"
    tempname fhdesc fhdescfull
    file open `fhdesc' using "`DESC_TEX'", write replace
    file open `fhdescfull' using "`DESC_TEX_FULL'", write replace

    file write `fhdescfull' "\documentclass{article}" _n
    file write `fhdescfull' "\usepackage[utf8]{inputenc}" _n
    file write `fhdescfull' "\usepackage[T1]{fontenc}" _n
    file write `fhdescfull' "\usepackage{multirow}" _n
    file write `fhdescfull' "\usepackage{booktabs}" _n
    file write `fhdescfull' "\usepackage{caption}" _n
    file write `fhdescfull' "\usepackage[margin=2.5cm]{geometry}" _n
    file write `fhdescfull' "\begin{document}" _n _n

    local desc_handles "`fhdesc' `fhdescfull'"
    foreach h of local desc_handles {
        file write `h' "\begin{table}[htbp]\centering" _n
        file write `h' "\caption{Descriptive statistics for the estimation sample of model (5) IV wind shift-share}" _n
        file write `h' "\label{tab:desc_stats_model5_ivshift}" _n
        file write `h' "\begin{tabular}{lccccc}" _n
        file write `h' "\toprule" _n
        file write `h' " & Mean & Std. Dev. & Pctl.25 & Pctl.50 & Pctl.75 \\\\" _n
        file write `h' "\cmidrule(lr){2-6}" _n

        file write `h' "\textit{Panel A. Age-Standardized Physical Inactivity Rate (\%)} &&&&& \\\\" _n
        quietly _descstats_fmt PI0 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Both & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt PI1 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Men & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt PI2 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Women & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        file write `h' "\midrule" _n

        file write `h' "\textit{Panel B. Population-Weighted PM\$_{2.5}\$ Exposure} &&&&& \\\\" _n
        quietly _descstats_fmt pm25_mean if sample_m5_desc, fmt("%9.2f")
        file write `h' "Mean PM\$_{2.5}\$ (\$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_1_le5 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 1 (\$\leq\$5 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_2_5to10 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 2 (5-10 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_3_10to15 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 3 (10-15 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_4_15to25 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 4 (15-25 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_5_25to35 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 5 (25-35 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pm25_nmeses_6_gt35 if sample_m5_desc, fmt("%9.2f")
        file write `h' "Months in Bin 6 (\$>\$35 \$\mu\$g/m\$^3\$) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        file write `h' "\midrule" _n

        file write `h' "\textit{Panel C. Population-Weighted Climate Confounders} &&&&& \\\\" _n
        quietly _descstats_fmt tmean_weighted if sample_m5_desc, fmt("%9.2f")
        file write `h' "Mean temperature (\$^\circ\$C) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt precipitation_weighted if sample_m5_desc, fmt("%12.2fc")
        file write `h' "Precipitation (mm/year) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt cld_weighted if sample_m5_desc, fmt("%9.2f")
        file write `h' "Cloud cover (\%) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt frs_weighted if sample_m5_desc, fmt("%9.2f")
        file write `h' "Frost days (days per year) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt vap_weighted if sample_m5_desc, fmt("%9.2f")
        file write `h' "Vapor pressure (hPa) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt wet_weighted if sample_m5_desc, fmt("%9.2f")
        file write `h' "Wet days (days per year) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        file write `h' "\midrule" _n

        file write `h' "\textit{Panel D. Socioeconomic and Health Confounders} &&&&& \\\\" _n
        quietly _descstats_fmt gdppc if sample_m5_desc, fmt("%12.2fc")
        file write `h' "GDP per capita (constant 2015 USD) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt deathr if sample_m5_desc, fmt("%9.2f")
        file write `h' "Death rate (per 1,000 population) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n
        quietly _descstats_fmt pop_urb if sample_m5_desc, fmt("%9.2f")
        file write `h' "Urban population (\%) & `r(mean)' & `r(sd)' & `r(p25)' & `r(p50)' & `r(p75)' \\\\" _n

        file write `h' "\bottomrule" _n
        file write `h' "\end{tabular}" _n
        file write `h' "\begin{minipage}{\textwidth}\footnotesize\textit{Notes:} "
        file write `h' "Statistics are computed on the common estimation sample used in model (5) IV wind shift-share in \texttt{regression\_IV\_shifts\_revised\_with\_poburb.do}. "
        file write `h' "The sample includes `N_DESC' country-year observations across `C_DESC' countries over `YMIN'--`YMAX'. "
        file write `h' "Both, Men, and Women correspond to PI0, PI1, and PI2, respectively. "
        file write `h' "PM\$_{2.5}\$ bin variables report the annual number of months in each WHO-based exposure category. "
        file write `h' "All statistics use the post-merge sample with non-missing outcomes, exposure, controls, and shift-share instruments.\end{minipage}" _n
        file write `h' "\end{table}" _n
    }

    file write `fhdescfull' _n "\end{document}" _n
    file close `fhdesc'
    file close `fhdescfull'
restore

* Close stored coefficients and export the combined CSV after
* writing the descriptive-statistics table.
postclose `mem_all'

preserve
    use "`coef_all'", clear
    order outcome model model_label spec_type term term_label beta se ll ul
    export delimited using "coef_allmodels_pm25.csv", replace
restore


cd "`PMDIR'"
set more off
log using "iv_pm25_resultados.log", text replace

foreach var in PI0 PI1 PI2 {
    foreach m in model3 model4 model5 {
        est restore `m'
        display "`var' - `m' : kpF = " %6.2f e(kpF) ///
                "   Hansen p = " %6.3f e(hansen_p) ///
                "   Endog p = " %6.3f e(endog_p) ///
                "   N = " %5.0f e(nobs)
    }
}
log close

