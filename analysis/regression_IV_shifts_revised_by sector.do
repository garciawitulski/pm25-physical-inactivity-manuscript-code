/**********************************************************************
 * MASTER SCRIPT – country-year panel with WHO bins, wind and upwind IV
 * + IV estimates by emission source category (Table_IV_sources_PI0.tex)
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

* Categorise according to WHO 2021 (µg/m³)
gen byte pm25_bin = .
replace pm25_bin = 1 if pm25 <= 5
replace pm25_bin = 2 if pm25 > 5  & pm25 <= 10
replace pm25_bin = 3 if pm25 > 10 & pm25 <= 15
replace pm25_bin = 4 if pm25 > 15 & pm25 <= 25
replace pm25_bin = 5 if pm25 > 25 & pm25 <= 35
replace pm25_bin = 6 if pm25 > 35

tab pm25_bin, gen(pmbin)   // pmbin1 … pmbin6 (0/1)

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

* Add World Bank region
merge m:1 objectid using "`regwb'", nogen
drop if missing(region_wb)

* 90° quadrant
gen byte wind_bin90 = floor(wind_dir/90) + 1 if !missing(wind_dir)
drop if missing(wind_bin90)

tab wind_bin90, gen(wbin)   // wbin1-wbin4 (0/1 per month)

* Monthly stagnation
gen byte stag_m = (wind_spd < 1) if !missing(wind_spd)

collapse (sum) wbin1-wbin4 stag_m (mean) wind_spd wind_dir, ///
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

* REGION_WB dummies (1–8) and interactions with bins
encode region_wb, gen(regWB)      // 1…8
tab regWB, gen(regWB_)            // regWB_1 … regWB_8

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
*====================================================================*

use "popurb_country_year.dta", clear
isid iso3 año
tempfile popurb
save "`popurb'", replace


*====================================================================* 
* 2TER. Country-year upwind SHIFT (CSVs written by "IV_processed_shifts_with wind_by sector.R")
*       → expanded to the objectid-year level with joinby
*       Using:
*         - shift_wind_country_year_month_TOTAL.csv
*         - shift_wind_country_year_month_bysector.csv
*====================================================================*

*------------------------------------------------------*
* 2.1 Monthly TOTAL SHIFT (instrument lnz_wind)
*------------------------------------------------------*
import delimited using ///
    "outputs/shift_wind_country_year_month_TOTAL.csv", ///
    varnames(1) encoding("UTF-8") clear

rename year año   // from 'year' to 'año'

* z_wind = annual sum of shift_wind_total (over the 12 months)
gen z_wind = shift_wind_total

collapse (sum) z_wind, by(iso3 año)

tempfile shift_tot
save "`shift_tot'", replace


*------------------------------------------------------*
* 2.2 Monthly SHIFT by sector → broad categories
*------------------------------------------------------*
import delimited using ///
    "outputs/shift_wind_country_year_month_bysector.csv", ///
    varnames(1) encoding("UTF-8") clear

rename year año

* If 'sector' is a labelled numeric variable, convert it to string
capture confirm string variable sector
if _rc != 0 {
    decode sector, gen(sector_name)
}
else {
    gen sector_name = sector
}

* 2.2.1 Generate the broad category
gen categoria = ""

* --- GROUP A: AVIATION (all air transport) ---
replace categoria = "Aviation"   if strpos(sector_name, "Aviation") > 0

* --- GROUP B: ENERGY (power plants) ---
replace categoria = "Energy"     if strpos(sector_name, "Energy") > 0

* --- GROUP C: INDUSTRY (manufacturing + fugitive emissions + solvents) ---
replace categoria = "Industry"   if strpos(sector_name, "Industry") > 0
replace categoria = "Industry"   if strpos(sector_name, "Fugitive") > 0
replace categoria = "Industry"   if strpos(sector_name, "Solvents") > 0

* --- GROUP D: TRANSPORT (road, shipping, brake wear, other) ---
replace categoria = "Transport"  if strpos(sector_name, "Transport") > 0
replace categoria = "Transport"  if strpos(sector_name, "transport") > 0
replace categoria = "Transport"  if strpos(sector_name, "Brake") > 0
replace categoria = "Transport"  if strpos(sector_name, "shipping") > 0

* --- GROUP E: RESIDENTIAL (heating, cooking) ---
replace categoria = "Residential" if strpos(sector_name, "Residential") > 0

* --- GROUP F: AGRICULTURE (crops, livestock, agricultural burning) ---
replace categoria = "Agriculture" if strpos(sector_name, "Agri") > 0

* --- GROUP G: WASTE ---
replace categoria = "Waste"      if strpos(sector_name, "Waste") > 0 & categoria == ""

* Check that no sector is left unclassified
tab sector_name if categoria == ""

* 2.2.2 z_wind by sector-month (using the variable shift_wind)
gen z_wind_month = shift_wind

* Collapse to country-year-category (summing over months)
collapse (sum) z_wind_month, by(iso3 año categoria)

* Reshape to wide: z_windAgriculture, z_windAviation, etc.
reshape wide z_wind_month, i(iso3 año) j(categoria) string

rename (z_wind_monthAgriculture ///
        z_wind_monthAviation   ///
        z_wind_monthEnergy     ///
        z_wind_monthIndustry   ///
        z_wind_monthResidential ///
        z_wind_monthTransport  ///
        z_wind_monthWaste)     ///
       (z_windAgriculture     ///
        z_windAviation        ///
        z_windEnergy          ///
        z_windIndustry        ///
        z_windResidential     ///
        z_windTransport       ///
        z_windWaste)

tempfile shift_cat
save "`shift_cat'", replace


*------------------------------------------------------*
* 2.3 Combine TOTAL + categories and expand to objectid
*------------------------------------------------------*
use "`shift_tot'", clear   // iso3 año z_wind (total)

merge 1:1 iso3 año using "`shift_cat'", nogen

* Log of the total instrument (annual, all sectors)
gen lnz_wind = ln(z_wind)

* Keep the study years
keep if inrange(año, 2000, 2022)

* Drop missing iso3 or placeholder codes
drop if missing(iso3) | iso3=="-99"

* Expand from iso3-year to objectid-year using the crosswalk
joinby iso3 using "`xwalk_iso'"

* Keep 2000–2020 (SHIFT is defined over that period)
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
                 frs_weighted vap_weighted wet_weighted income1 income2 income3 income4 income5, ///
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
* 5. OUTCOME (PI0)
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
* 6. FINAL MERGE (base panel = climate + controls + PI0 + PM2.5)
*       → wind and SHIFT are then added without expanding the panel
*====================================================================*

* 6.1 Base panel: strict intersection of climate + controls + PI0 + PM2.5
use "`climate'", clear

merge 1:1 objectid año using "`controls'", keep(match) nogen
merge 1:1 objectid año using "`outcome'",  keep(match) nogen
merge 1:1 objectid año using "`pm25_bins'", keep(match) nogen

* The base panel now holds only observations present in all 4 sources.
* Drop countries that clearly have no data
drop if inlist(objectid, 25, 85, 86, 155, 158, 215)

* 6.2 Add iso3 (for reference) without expanding the panel
merge m:1 objectid using "`xwalk_iso'", gen(_m_iso)
drop if _m_iso == 2   // drop units present only in the crosswalk
* (_m_iso = 1 or 3 remain; 1 flags observations without iso3 in the crosswalk)

* 6.2BIS Add urban population (pop_urb) + country by iso3-year
merge m:1 iso3 año using "`popurb'", gen(_m_popurb)
drop if _m_popurb == 2

* 6.3 Add WIND and IVs – do not expand the base panel
merge 1:1 objectid año using "`wind_iv'", gen(_m_wind)
drop if _m_wind == 2   // rows that came only from the wind file (not wanted)

* 6.4 Add the monthly upwind SHIFT – do not expand the base panel
merge 1:1 objectid año using "`shift'", gen(_m_shift)
drop if _m_shift == 2  // rows only in SHIFT, without the other information

* 6.5 Cleaning: make sure the key variables are defined
drop if missing(PI0)
drop if missing(pm25_mean)
drop if missing(gdppc) | missing(deathr)
drop if missing(tmean_weighted)

* 6.6 Log transform of PM2.5
gen lnpm25 = ln(pm25_mean)

compress
save "final_country_año_panel.dta", replace


*******************************************************
* PM2.5 & Physical inactivity – Coef. for figures    *
*******************************************************

clear all
set more off

cd "`PMDIR'"

*======================================================*
* 1. Load the base panel and define its structure     *
*======================================================*

use "final_country_año_panel.dta", clear
xtset objectid año

* Common controls
local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* PM2.5 bins (months in each WHO range)
local pm25bins  "pm25_nmeses_2_5to10 pm25_nmeses_3_10to15 pm25_nmeses_4_15to25 pm25_nmeses_5_25to35 pm25_nmeses_6_gt35"

*======================================================*
* 2. ANNUAL UPWIND SHIFT – Add it to the panel        *
*    using shift_geom_country_year_byquadrant.csv     *
*======================================================*

tempfile panelbase
save "`panelbase'", replace

import delimited using ///
    "outputs/shift_geom_country_year_byquadrant.csv", ///
    varnames(1) encoding("UTF-8") clear

capture confirm variable año
if _rc {
    capture confirm variable year
    if !_rc rename year año
}

* Logs of the quadrant components (annual instruments)
gen lnq1 = ln(shift_q1)
gen lnq2 = ln(shift_q2)
gen lnq3 = ln(shift_q3)
gen lnq4 = ln(shift_q4)

* (Optional) logs of the geometric totals, in case they are needed later
capture confirm variable shift_geom_total
if !_rc gen lnshift_geom_total = ln(shift_geom_total)

capture confirm variable shift_geom_dw
if !_rc gen lnshift_geom_dw = ln(shift_geom_dw)

* Keep the study years
keep if inrange(año, 2000, 2022)

* Drop missing iso3 or placeholder codes
drop if missing(iso3) | iso3=="-99"

* Expand from iso3-year to objectid-year using the crosswalk
joinby iso3 using "`xwalk_iso'"

* The annual SHIFT is usually defined for 2000–2020
keep if inrange(año, 2000, 2020)

isid objectid año

tempfile shift2
save "`shift2'", replace

* Return to the base panel and attach the alternative annual SHIFT
use "`panelbase'", clear
merge 1:1 objectid año using "`shift2'", gen(_m_shift2)
drop if _m_shift2 == 2         // obs only in SHIFT2

drop if año>2020
drop if iso3=="-99"

xtset objectid año

*======================================================*
* 3. Create lnpm25_10 and basic labels                 *
*======================================================*

scalar L10 = ln(1.1)
capture drop lnpm25_10
gen lnpm25_10 = lnpm25 / L10
label var lnpm25_10 "PM2.5 (10\% increase)"

* (optional) labels for bins, climate, etc.
label var pm25_nmeses_2_5to10   "5–10 µg/m3"
label var pm25_nmeses_3_10to15  "10–15 µg/m3"
label var pm25_nmeses_4_15to25  "15–25 µg/m3"
label var pm25_nmeses_5_25to35  "25–35 µg/m3"
label var pm25_nmeses_6_gt35    ">35 µg/m3"

*======================================================*
* 4. Save the final panel in a tempfile for reuse      *
*======================================================*

tempfile panel_final
save "`panel_final'", replace

*======================================================*
* 5. Loop over outcome and model                       *
*    Output: coefficients_for_figures_PI*.dta/csv      *
*======================================================*

foreach var in PI0 PI1 PI2 {

    *----------------------------------------------*
    * 5.1 Initialise the file coef_temp_`var'      *
    *----------------------------------------------*
    preserve
        clear
        set obs 0
        gen bin      = .
        gen coef     = .
        gen ci_lower = .
        gen ci_upper = .
        gen model    = .
        gen outcome  = "`var'"
        save "coef_temp_`var'.dta", replace
    restore

    *----------------------------------------------*
    * 5.2 Loop over models 1 to 5                  *
    *----------------------------------------------*
    foreach m of numlist 1/5 {

        preserve
            * Always reload the full panel
            use "`panel_final'", clear

            local outcome_var `var'

            *==============================*
            * Model 1: OLS lnpm25_10      *
            *==============================*
            if `m' == 1 {

                quietly reghdfe `outcome_var' lnpm25_10 ///
                    `climate' `socioecon', ///
                    absorb(objectid año) vce(cluster objectid)

                scalar b_lnpm  = _b[lnpm25_10]
                scalar se_lnpm = _se[lnpm25_10]

                clear
                set obs 1
                gen bin      = 1
                gen model    = `m'
                gen outcome  = "`outcome_var'"
                gen coef     = b_lnpm
                gen ci_lower = b_lnpm - 1.96*se_lnpm
                gen ci_upper = b_lnpm + 1.96*se_lnpm
            }

            *==============================*
            * Model 2: WHO bins           *
            *==============================*
            else if `m' == 2 {

                quietly reghdfe `outcome_var' `pm25bins' ///
                    `climate' `socioecon', ///
                    absorb(objectid año) vce(cluster objectid)

                foreach b of local pm25bins {
                    scalar b_`b'  = _b[`b']
                    scalar se_`b' = _se[`b']
                }

                clear
                local nbins : word count `pm25bins'
                local nrows = `nbins' + 1   // row 1 = base category (0), 2..nrows = bins

                set obs `nrows'
                gen bin      = _n
                gen model    = `m'
                gen outcome  = "`outcome_var'"
                gen coef     = 0
                gen ci_lower = 0
                gen ci_upper = 0

                local row = 2
                foreach b of local pm25bins {
                    replace coef     = b_`b'               if bin == `row'
                    replace ci_lower = b_`b' - 1.96*se_`b' if bin == `row'
                    replace ci_upper = b_`b' + 1.96*se_`b' if bin == `row'
                    local ++row
                }
            }

            *==============================*
            * Model 3: 2SLS wind          *
            *==============================*
            else if `m' == 3 {

                capture confirm variable _m_wind
                if !_rc local cond_wind "_m_wind==3"
                else    local cond_wind "1"

                quietly ivreg2 `outcome_var' ///
                    (lnpm25_10 = i_reg*_bin2 i_reg*_bin3 i_reg*_bin4 p_stag) ///
                    `climate' `socioecon' i.objectid i.año ///
                    if `cond_wind', ///
                    partial(i.objectid i.año) cluster(objectid) first ///
                    endog(lnpm25_10)

                scalar b_lnpm  = _b[lnpm25_10]
                scalar se_lnpm = _se[lnpm25_10]

                clear
                set obs 1
                gen bin      = 1
                gen model    = `m'
                gen outcome  = "`outcome_var'"
                gen coef     = b_lnpm
                gen ci_lower = b_lnpm - 1.96*se_lnpm
                gen ci_upper = b_lnpm + 1.96*se_lnpm
            }

            *==============================*
            * Model 4: 2SLS annual directional SHIFT *
            *==============================*
            else if `m' == 4 {

                capture confirm variable lnq1
                if _rc {
                    di as error "lnq1 no existe; se omite modelo 4 para `outcome_var'"
                    clear
                    set obs 0
                }
                else {
                    capture confirm variable _m_shift2
                    if !_rc local cond_shift2 "_m_shift2==3"
                    else    local cond_shift2 "1"

                    quietly ivreg2 `outcome_var' ///
                        (lnpm25_10 = lnq1 lnq2 lnq3 lnq4) ///
                        `climate' `socioecon' i.objectid i.año ///
                        if `cond_shift2', ///
                        partial(i.objectid i.año) cluster(objectid) first ///
                        endog(lnpm25_10)

                    scalar b_lnpm  = _b[lnpm25_10]
                    scalar se_lnpm = _se[lnpm25_10]

                    clear
                    set obs 1
                    gen bin      = 1
                    gen model    = `m'
                    gen outcome  = "`outcome_var'"
                    gen coef     = b_lnpm
                    gen ci_lower = b_lnpm - 1.96*se_lnpm
                    gen ci_upper = b_lnpm + 1.96*se_lnpm
                }
            }

            *==============================*
            * Model 5: 2SLS monthly wind-adjusted SHIFT        *
            *==============================*
            else if `m' == 5 {

                capture confirm variable lnz_wind
                if _rc {
                    di as error "lnz_wind no existe; se omite modelo 5 para `outcome_var'"
                    clear
                    set obs 0
                }
                else {

                    capture confirm variable _m_shift
                    if !_rc local cond_shift "_m_shift==3"
                    else    local cond_shift "1"

                    quietly ivreg2 `outcome_var' ///
                        (lnpm25_10 = lnz_wind) ///
                        `climate' `socioecon' i.objectid i.año ///
                        if `cond_shift', ///
                        partial(i.objectid i.año) cluster(objectid) first ///
                        endog(lnpm25_10)

                    scalar b_lnpm  = _b[lnpm25_10]
                    scalar se_lnpm = _se[lnpm25_10]

                    clear
                    set obs 1
                    gen bin      = 1
                    gen model    = `m'
                    gen outcome  = "`outcome_var'"
                    gen coef     = b_lnpm
                    gen ci_lower = b_lnpm - 1.96*se_lnpm
                    gen ci_upper = b_lnpm + 1.96*se_lnpm
                }
            }

            tempfile temp
            save `temp'

            use "coef_temp_`var'.dta", clear
            append using `temp'
            save "coef_temp_`var'.dta", replace

        restore
    }

    preserve
        use "coef_temp_`var'.dta", clear
        save "coefficients_for_figures_`var'.dta", replace
        export delimited using "coefficients_for_figures_`var'.csv", replace
    restore

}   // end foreach var

*======================================================*
* 6. LaTeX tables by outcome (PI0, PI1, PI2)           *
*======================================================*

foreach var in PI0 PI1 PI2 {

    use "`panel_final'", clear
    xtset objectid año
    eststo clear

    * Model 1: OLS lnpm25_10
    eststo m1_`var': reghdfe `var' lnpm25_10 ///
        `climate' `socioecon', ///
        absorb(objectid año) vce(cluster objectid)
    estadd scalar nobs = e(N)

    * Model 2: WHO bins
    eststo m2_`var': reghdfe `var' `pm25bins' ///
        `climate' `socioecon', ///
        absorb(objectid año) vce(cluster objectid)
    estadd scalar nobs = e(N)

    * Model 3: 2SLS wind
    capture confirm variable _m_wind
    if !_rc local cond_wind "_m_wind==3"
    else    local cond_wind "1"

    eststo m3_`var': ivreg2 `var' ///
        (lnpm25_10 = i_reg*_bin2 i_reg*_bin3 i_reg*_bin4 p_stag) ///
        `climate' `socioecon' i.objectid i.año ///
        if `cond_wind', ///
        partial(i.objectid i.año) cluster(objectid) first ///
        endog(lnpm25_10)

    scalar kpF3 = e(widstat)
    estadd scalar kpF = kpF3

    scalar hansen_p3 = .
    capture scalar hansen_p3 = e(Jp)
    estadd scalar hansen_p = hansen_p3

    matrix E3 = e(endog)
    scalar endog_stat3 = E3[1,1]
    scalar endog_df3   = E3[1,2]
    scalar endog_p3    = chi2tail(endog_df3, endog_stat3)
    estadd scalar endog_p = endog_p3

    estadd scalar nobs = e(N)

    * Model 4: 2SLS annual directional SHIFT
    capture confirm variable lnq1
    if _rc {
        di as error "lnq1 no existe; se omite modelo 4 para `var'"
    }
    else {
        capture confirm variable _m_shift2
        if !_rc local cond_shift2 "_m_shift2==3"
        else    local cond_shift2 "1"

        eststo m4_`var': ivreg2 `var' ///
            (lnpm25_10 = lnq1 lnq2 lnq3 lnq4) ///
            `climate' `socioecon' i.objectid i.año ///
            if `cond_shift2', ///
            partial(i.objectid i.año) cluster(objectid) first ///
            endog(lnpm25_10)

        scalar kpF4 = e(widstat)
        estadd scalar kpF = kpF4

        scalar hansen_p4 = .
        capture scalar hansen_p4 = e(Jp)
        estadd scalar hansen_p = hansen_p4

        matrix E4 = e(endog)
        scalar endog_stat4 = E4[1,1]
        scalar endog_df4   = E4[1,2]
        scalar endog_p4    = chi2tail(endog_df4, endog_stat4)
        estadd scalar endog_p = endog_p4

        estadd scalar nobs = e(N)
    }

    * Model 5: 2SLS monthly wind-adjusted SHIFT
    capture confirm variable lnz_wind
    if _rc {
        di as error "lnz_wind no existe; se omite modelo 5 para `var'"
    }
    else {
        capture confirm variable _m_shift
        if !_rc local cond_shift "_m_shift==3"
        else    local cond_shift "1"

        eststo m5_`var': ivreg2 `var' ///
            (lnpm25_10 = lnz_wind) ///
            `climate' `socioecon' i.objectid i.año ///
            if `cond_shift', ///
            partial(i.objectid i.año) cluster(objectid) first ///
            endog(lnpm25_10)

        scalar kpF5 = e(widstat)
        estadd scalar kpF = kpF5

        scalar hansen_p5 = .
        capture scalar hansen_p5 = e(Jp)
        estadd scalar hansen_p = hansen_p5

        matrix E5 = e(endog)
        scalar endog_stat5 = E5[1,1]
        scalar endog_df5   = E5[1,2]
        scalar endog_p5    = chi2tail(endog_df5, endog_stat5)
        estadd scalar endog_p = endog_p5

        estadd scalar nobs = e(N)
    }

    local filename = cond("`var'"=="PI0", "Table_PM25_PI0.tex", ///
                    cond("`var'"=="PI1", "Table_PM25_PI1.tex", "Table_PM25_PI2.tex"))

    esttab m1_`var' m2_`var' m3_`var' m4_`var' m5_`var' using "`filename'", replace ///
        style(tex) booktabs ///
        label ///
        drop(_cons) ///
        refcat(pm25_nmeses_2_5to10 "5$<$ µg/m3 (Ref.)", nolabel) ///
        prehead("\documentclass{article}" ///
               "\usepackage{booktabs}" ///
               "\usepackage{geometry}" ///
               "\usepackage{lscape}" ///
               "\geometry{margin=2.5cm}" ///
               "\begin{document}" ///
               "\begin{landscape}" ///
               "\begin{table}[htbp]" ///
               "\centering" ///
               "\caption{Effect of PM2.5 on Physical inactivity (`var')}" ///
               "\begin{tabular}{lccccc}" ///
               "\toprule" ///
               "\cmidrule(lr){2-6}" ///
               "& (1) OLS & (2) Bins OMS & (3) IV wind bins x region & (4) IV directional shift-share & (5) IV wind shift-share \\" ///
               "\midrule") ///
        collabels(none) ///
        alignment(lccccc) ///
        cells(b(fmt(%9.3f) star) se(fmt(%9.3f) par)) ///
        starlevels(* 0.10 ** 0.05 *** 0.01) ///
        gaps ///
        stats(kpF hansen_p endog_p nobs, ///
              fmt(%9.2f %9.3f %9.3f %9.0f) ///
              labels("Kleibergen–Paap F" ///
                     "Hansen p-value" ///
                     "Endogeneity p-value" ///
                     "Observations")) ///
        prefoot("\midrule") ///
        postfoot("\bottomrule" ///
            "\end{tabular}" ///
            "\begin{minipage}{\textwidth}" ///
            "\footnotesize\textit{Notes:} Model 1: OLS with continuous log PM2.5 (scaled so the coefficient is the change in outcome associated with a 10 percent increase in PM2.5). " ///
            "Model 2: OLS with WHO-based PM2.5 exposure bins. " ///
            "Model 3: 2SLS using annual wind-bin by region interactions plus the annual stagnation share as instruments. " ///
            "Model 4: 2SLS using four directional shift-share components built from foreign emissions allocated to geographic quadrants using distance-decay weights. " ///
            "Model 5: 2SLS using the log of a wind-adjusted imported-pollution index built from foreign emissions weighted by distance and wind alignment. " ///
            "Model 5 is the preferred specification for downstream projections and burden calculations. " ///
            "All models include country and year fixed effects and cluster-robust standard errors at the country level. " ///
            "*** p$<$0.01, ** p$<$0.05, * p$<$0.10." ///
            "\end{minipage}" ///
            "\end{table}" ///
            "\end{landscape}" ///
            "\end{document}")

}   // end foreach var


*******************************************************
* IV by broad emission source category               *
* Outcome: PI0                                       *
*******************************************************

use "`panel_final'", clear
xtset objectid año

local categorias "Agriculture Aviation Energy Industry Residential Transport Waste"

* Logs for each category: z_windAgriculture, z_windAviation, etc.
foreach c of local categorias {
    gen ln_z_wind_`c' = ln(z_wind`c')
}

eststo clear

local model_list  ""
local title_list  ""

foreach c of local categorias {
    
    di as text "Corriendo modelo para Categoría: `c'"
    
    quietly count if !missing(ln_z_wind_`c') & _m_shift==3
    if r(N) > 0 {
        
        quietly eststo model_`c': ivreg2 PI0 ///
            (lnpm25_10 = ln_z_wind_`c') ///
            `climate' `socioecon' i.objectid i.año ///
            if _m_shift==3, ///
            partial(i.objectid i.año) cluster(objectid) first ///
            endog(lnpm25_10)
        
        scalar kpF      = e(widstat)
        scalar hansen_p = .
        capture scalar hansen_p = e(Jp)

        matrix E = e(endog)
        scalar endog_stat = E[1,1]
        scalar endog_df   = E[1,2]
        scalar endog_p    = chi2tail(endog_df, endog_stat)
        
        estadd scalar kpF      = kpF
        estadd scalar hansen_p = hansen_p
        estadd scalar endog_p  = endog_p
        
        estadd local sector_iv "`c'"
        
        local model_list "`model_list' model_`c'"
        local title_list "`title_list' `c'"
    }
    else {
        di as error "Advertencia: la categoría `c' no tiene datos suficientes (ln_z_wind_`c' missing en _m_shift==3)."
    }
}

esttab `model_list' using "Table_IV_sources_PI0.tex", replace ///
    style(tex) booktabs ///
    label ///
    keep(lnpm25_10) ///
    b(3) se(3) ///
    starlevels(* 0.10 ** 0.05 *** 0.01) ///
    mtitles(`title_list') ///
    stats(kpF hansen_p endog_p N, ///
          fmt(2 3 3 0) ///
          labels("Kleibergen–Paap F" ///
                 "Hansen p-value" ///
                 "Endogeneity p-value" ///
                 "Observations")) ///
    prehead("\documentclass{article}" ///
           "\usepackage{booktabs}" ///
           "\usepackage{geometry}" ///
           "\usepackage{lscape}" ///
           "\geometry{margin=2.5cm}" ///
           "\begin{document}" ///
           "\begin{landscape}" ///
           "\begin{table}[htbp]" ///
           "\centering" ///
           "\caption{IV estimates by emission source category (Outcome: PI0)}" ///
           "\begin{tabular}{lccccccc}" ///
           "\toprule" ///
           "\cmidrule(lr){2-8}" ///
           "& Agriculture & Aviation & Energy & Industry & Residential & Transport & Waste \\" ///
           "\midrule") ///
    collabels(none) ///
    alignment(lccccccc) ///
    prefoot("\midrule") ///
    postfoot("\bottomrule" ///
        "\end{tabular}" ///
        "\begin{minipage}{\textwidth}" ///
        "\footnotesize\textit{Notes:} Each column reports 2SLS estimates of the effect of PM2.5 (log, scaled so that the coefficient corresponds to a 10\% increase) on physical inactivity (PI0), using a sector-specific monthly wind-adjusted shift-share instrument based on foreign emissions from the indicated source category (Agriculture, Aviation, Energy, Industry, Residential, Transport, or Waste). " ///
        "This sector table decomposes the preferred Model 5 monthly wind-adjusted IV family. " ///
        "All models include country and year fixed effects, as well as climate and socioeconomic controls, with standard errors clustered at the country level. " ///
        "Kleibergen–Paap F reports the first-stage weak-instrument statistic; Hansen p-value tests overidentifying restrictions when applicable; Endogeneity p-value corresponds to the Durbin–Wu–Hausman test of endogeneity of PM2.5. " ///
        "*** p$<$0.01, ** p$<$0.05, * p$<$0.10." ///
        "\end{minipage}" ///
        "\end{table}" ///
        "\end{landscape}" ///
        "\end{document}")
