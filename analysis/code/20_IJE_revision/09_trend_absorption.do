*==============================================================================*
* How much within-country variation country-specific linear trends remove
* from the outcome and the exposure.
* Variance of residuals after country and year fixed effects, and after
* adding country-specific linear trends, in the main estimation sample.
* Output: outputs/ije_revision/trend_absorption.csv, updown_within_correlation.csv
* Reported in: Supplementary Methods S5 (text).
* Run from the project root (analysis/). Requires ivreg2, ranktest, reghdfe.
*==============================================================================*
version 15.0
clear all
set more off
set matsize 2000
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted lnGDPpc deathr pop_urb i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)
tempfile res
tempname pf
postfile `pf' str20 variable double(sd_fe sd_trend share_left share_removed) using `res', replace
foreach v in PI0 lnpm25_10 {
    quietly reghdfe `v', absorb(objectid año) resid(r1_`v')
    quietly reghdfe `v', absorb(objectid año objectid#c.año) resid(r2_`v')
    quietly summarize r1_`v'
    local v1 = r(Var)
    quietly summarize r2_`v'
    local v2 = r(Var)
    post `pf' ("`v'") (sqrt(`v1')) (sqrt(`v2')) (`v2'/`v1') (1 - `v2'/`v1')
}
postclose `pf'
use `res', clear
export delimited using "outputs/ije_revision/trend_absorption.csv", replace
list, clean noobs

* --- Within-country correlation of the rebuilt upwind and downwind indices,
*     after country and year fixed effects.
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted lnGDPpc deathr pop_urb i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)
rename año year
merge m:1 iso3 year using "outputs/ije_revision/index_upwind_downwind_country_year.dta", keepusing(lnz_up lnz_down) keep(master match) nogen
rename year año
quietly reghdfe lnz_up, absorb(objectid año) resid(ru)
quietly reghdfe lnz_down, absorb(objectid año) resid(rd)
quietly corr ru rd
local r = r(rho)
clear
set obs 1
gen str60 quantity = "Within-country correlation, upwind and downwind indices"
gen double value = `r'
export delimited using "outputs/ije_revision/updown_within_correlation.csv", replace
list, clean noobs
