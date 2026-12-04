*==============================================================================*
* IV robustness suite for the benchmark PM2.5 -> physical-inactivity estimate.
* Reproduces the benchmark and runs the additional specifications reported in
* Table 1 (Panel C) and Supplementary Table S6 of the paper. Outputs
* outputs/derived/iv_robustness_results.csv, which
* scripts/validation/build_iv_robustness_table.R turns into the LaTeX table.
* Run from the project root (the folder analysis/):
*   StataMP-64 /e do scripts/validation/iv_robustness.do
* Requires: ivreg2, ranktest, reghdfe (ssc install).
*==============================================================================*
version 15.0
clear all
set more off
set matsize 800

use "final_country_año_panel.dta", clear
xtset objectid año

capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
capture confirm variable lnz_wind
if _rc gen lnz_wind = ln(shift_q1+shift_q2+shift_q3+shift_q4)
capture confirm variable regWB
if _rc encode region_wb, gen(regWB)

local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* wind-condition controls: use whichever exist in the panel
local windctrl ""
foreach v in wind_spd wind_speed wind_spd_mean p_stag stag_share p_wdirty {
    capture confirm variable `v'
    if _rc==0 local windctrl "`windctrl' `v'"
}

tempfile res
tempname pf
postfile `pf' str44 spec double beta se ll ul pval kpF nobs nclust using "`res'", replace
program define _post_row
    args tag
    post $pfh ("`tag'") (_b[lnpm25_10]) (_se[lnpm25_10]) ///
        (_b[lnpm25_10]-1.96*_se[lnpm25_10]) (_b[lnpm25_10]+1.96*_se[lnpm25_10]) ///
        (2*normal(-abs(_b[lnpm25_10]/_se[lnpm25_10]))) ///
        (cond(e(widstat)<., e(widstat), .)) (e(N)) (e(N_clust))
end
global pfh `pf'

* 1. Benchmark
ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año, ///
    partial(i.objectid i.año) cluster(objectid)
_post_row "1. Benchmark (country + year FE)"

* 2. Country-specific linear trends
capture ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año i.objectid#c.año, ///
    partial(i.objectid i.año i.objectid#c.año) cluster(objectid)
if _rc==0 _post_row "2. + country-specific linear trends"

* 3. Region-by-year FE
capture ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.regWB#i.año, ///
    partial(i.objectid i.regWB#i.año) cluster(objectid)
if _rc==0 _post_row "3. + region-by-year fixed effects"

* 4. + wind-condition controls
if "`windctrl'" != "" {
    capture ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' `windctrl' i.objectid i.año, ///
        partial(i.objectid i.año) cluster(objectid)
    if _rc==0 _post_row "4. + wind-condition controls"
}

* 5. Two-way clustering
capture ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año, ///
    partial(i.objectid i.año) cluster(objectid año)
if _rc==0 _post_row "5. Two-way clustered SE (country, year)"

* 6. OLS
capture reghdfe PI0 lnpm25_10 `climate' `socioecon', absorb(objectid año) vce(cluster objectid)
if _rc==0 _post_row "6. OLS (for comparison)"

* 7. Leave-one-region-out
levelsof regWB, local(regs)
foreach r of local regs {
    local rname : label (regWB) `r'
    capture ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if regWB!=`r', ///
        partial(i.objectid i.año) cluster(objectid)
    if _rc==0 _post_row "LOO: drop `rname'"
}
postclose `pf'

use "`res'", clear
export delimited using "outputs/derived/iv_robustness_results.csv", replace
