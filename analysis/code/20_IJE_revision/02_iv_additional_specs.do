*==============================================================================*
* Additional IV specifications of the revised manuscript.
*  - Main analysis reproduced (check against 2.461, F 59.8).
*  - Country-specific linear trends and exclusion of Europe and
*    Central Asia, with first stage, reduced form and Anderson-Rubin set.
*  - Main analysis without crude death rate.
*  - Rebuilt upwind index vs downwind (wind rotated 180 degrees)
*    index: first stage and reduced form, separately and jointly.
*  - Standard errors allowing correlation between receptor
*    countries within d km (spatial HAC on country scores; d = 0 reproduces
*    clustering by country).
* Output: outputs/ije_revision/iv_additional_specs.csv and
*         outputs/ije_revision/iv_spatial_se.csv
* Reported in: Table 1, Panel C (country-specific trends row) and Panel D;
*         Supplementary Table S9, Panels B and D.
* Run from the project root (analysis/). Requires ivreg2, ranktest, reghdfe.
*==============================================================================*
version 15.0
clear all
set more off
set matsize 2000

use "final_country_año_panel.dta", clear
xtset objectid año
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)

local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"
local socio_nodr "lnGDPpc pop_urb"

* rebuilt upwind and downwind indices
rename año year
merge m:1 iso3 year using "outputs/ije_revision/index_upwind_downwind_country_year.dta", ///
    keepusing(lnz_up lnz_down) keep(master match) gen(_m_ud)
rename year año

* main estimation sample
ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
gen byte s_main = e(sample)
di "Main: b=" %6.3f _b[lnpm25_10] " se=" %6.3f _se[lnpm25_10] " F=" %5.1f e(widstat) " N=" e(N)

tempfile res
tempname pf
postfile `pf' str60 spec double(b se ll ul kpF fs_b fs_se rf_b rf_se) str80 ar_set ///
    double(N nclust) using `res', replace

* Anderson-Rubin 95% set, just-identified case, cluster-robust by country.
* On FWL residuals (fixed effects and covariates partialled out):
*   rf = z'y/z'z, fs = z'd/z'z, joint cluster covariance of (rf, fs);
*   set = {b : (rf - b*fs)^2 <= 3.8415*(Vrr - 2b*Vrf + b^2*Vff)}.
quietly do "code/20_IJE_revision/_arset.do"

* generic routine: IV, first stage, reduced form, AR set
capture program drop runspec
program define runspec
    args tag ifvar absorbspec ctrls z
    local fe "i.objectid i.año"
    if "`absorbspec'" == "trend" local fe "i.objectid i.año i.objectid#c.año"
    local ab "objectid año"
    if "`absorbspec'" == "trend" local ab "objectid año objectid#c.año"
    quietly ivreg2 PI0 (lnpm25_10 = `z') `ctrls' `fe' if `ifvar', ///
        partial(`fe') cluster(objectid)
    local b  = _b[lnpm25_10]
    local se = _se[lnpm25_10]
    local F  = e(widstat)
    local N  = e(N)
    local G  = e(N_clust)
    tempvar ss ry rd rz
    gen byte `ss' = e(sample)
    quietly reghdfe lnpm25_10 `z' `ctrls' if `ss', absorb(`ab') vce(cluster objectid)
    local fsb = _b[`z']
    local fsse = _se[`z']
    quietly reghdfe PI0 `z' `ctrls' if `ss', absorb(`ab') vce(cluster objectid)
    local rfb = _b[`z']
    local rfse = _se[`z']
    quietly reghdfe PI0 `ctrls' if `ss', absorb(`ab') resid(`ry')
    quietly reghdfe lnpm25_10 `ctrls' if `ss', absorb(`ab') resid(`rd')
    quietly reghdfe `z' `ctrls' if `ss', absorb(`ab') resid(`rz')
    preserve
    quietly keep if `ss'
    sort objectid año
    mata: st_local("arset", arset("`ry'", "`rd'", "`rz'", "objectid", `rfse'))
    restore
    post $PF ("`tag'") (`b') (`se') (`b'-1.96*`se') (`b'+1.96*`se') (`F') ///
        (`fsb') (`fsse') (`rfb') (`rfse') ("`arset'") (`N') (`G')
    di as res "`tag': b=" %6.3f `b' " (" %6.3f `b'-1.96*`se' ", " %6.3f `b'+1.96*`se' ") F=" %5.1f `F' ///
        " FS=" %6.3f `fsb' " (se " %5.3f `fsse' ") RF=" %6.3f `rfb' " (se " %5.3f `rfse' ") AR: `arset' N=`N' G=`G'"
end
global PF `pf'

local ctrl_all "`climate' `socioecon'"
local ctrl_nodr "`climate' `socio_nodr'"
local feB "i.objectid i.año"
gen byte s_noeca = s_main & region_wb != "Europe & Central Asia"
gen byte s_up    = s_main & !missing(lnz_up)
gen byte s_down  = s_main & !missing(lnz_down)

runspec "Main analysis"                      s_main  base  "`ctrl_all'"  lnz_wind
runspec "Country-specific linear trends"     s_main  trend "`ctrl_all'"  lnz_wind
runspec "Excluding Europe and Central Asia"  s_noeca base  "`ctrl_all'"  lnz_wind
runspec "Without crude death rate"           s_main  base  "`ctrl_nodr'" lnz_wind
runspec "Rebuilt upwind index"               s_up    base  "`ctrl_all'"  lnz_up
runspec "Downwind index (wind rotated 180)"  s_down  base  "`ctrl_all'"  lnz_down
postclose `pf'

* --- joint first stage and reduced form: upwind and downwind together
di as txt _n "Joint first stage (rebuilt upwind and downwind):"
reghdfe lnpm25_10 lnz_up lnz_down `ctrl_all' if s_main, absorb(`feB') vce(cluster objectid)
test lnz_up = lnz_down
di as txt _n "Joint reduced form (rebuilt upwind and downwind):"
reghdfe PI0 lnz_up lnz_down `ctrl_all' if s_main, absorb(`feB') vce(cluster objectid)
test lnz_up = lnz_down
di as txt _n "IV with downwind index as a control:"
ivreg2 PI0 (lnpm25_10 = lnz_up) lnz_down `ctrl_all' i.objectid i.año if s_main, ///
    partial(i.objectid i.año) cluster(objectid)

use `res', clear
export delimited using "outputs/ije_revision/iv_additional_specs.csv", replace
list spec b ll ul kpF fs_b rf_b ar_set N nclust, clean noobs

*------------------------------------------------------------------------------*
* Spatial HAC: correlation between receptor countries within d km
*------------------------------------------------------------------------------*
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
local b_iv = _b[lnpm25_10]
local se_cl = _se[lnpm25_10]
keep if e(sample)
* partial out fixed effects and covariates (Frisch-Waugh-Lovell)
foreach v in PI0 lnpm25_10 lnz_wind {
    quietly reghdfe `v' `climate' `socioecon', absorb(objectid año) resid(r_`v')
}
* country coordinates
preserve
use "WB_countries_Admin0_10m/WB_countries_Admin0_10m.dta", clear
gen str3 iso3 = ISO_A3
replace iso3 = ISO_A3_EH if iso3 == "-99"
replace iso3 = WB_A3     if iso3 == "-99"
duplicates drop iso3, force
keep iso3 lat lon
tempfile cc
save `cc'
restore
merge m:1 iso3 using `cc', keep(master match) gen(_m_cc)
count if _m_cc == 1
sort objectid año
mata:
    y  = st_data(., "r_PI0")
    d  = st_data(., "r_lnpm25_10")
    z  = st_data(., "r_lnz_wind")
    id = st_data(., "objectid")
    la = st_data(., "lat")
    lo = st_data(., "lon")
    b  = (z'y)/(z'd)
    e  = y - d*b
    s  = z:*e
    info = panelsetup(id, 1)
    G  = rows(info)
    S  = J(G, 1, .)
    LA = J(G, 1, .)
    LO = J(G, 1, .)
    for (g = 1; g <= G; g++) {
        S[g]  = sum(s[|info[g,1] \ info[g,2]|])
        LA[g] = la[info[g,1]]
        LO[g] = lo[info[g,1]]
    }
    r = pi()/180
    D = J(G, G, 0)
    for (i = 1; i <= G; i++) {
        for (j = 1; j <= G; j++) {
            a = sin((LA[j]-LA[i])*r/2)^2 + cos(LA[i]*r)*cos(LA[j]*r)*sin((LO[j]-LO[i])*r/2)^2
            D[i,j] = 2*6378.137*asin(min((1, sqrt(a))))
        }
    }
    zd = z'd
    cut = (0, 500, 1000, 2000, 3000)
    out = J(cols(cut), 4, .)
    for (k = 1; k <= cols(cut); k++) {
        K = (D :<= cut[k])
        meat = S' * K * S
        se = sqrt(meat) / abs(zd) * sqrt(G/(G-1))
        out[k,.] = (cut[k], b, se, sqrt(meat)/abs(zd))
    }
    st_matrix("SP", out)
end
matrix colnames SP = cutoff_km beta se_dfadj se_raw
matrix list SP
di "ivreg2 clustered SE (reference) = " %8.4f `se_cl' "  beta = " %8.4f `b_iv'
clear
svmat SP, names(col)
gen ll = beta - 1.96*se_dfadj
gen ul = beta + 1.96*se_dfadj
export delimited using "outputs/ije_revision/iv_spatial_se.csv", replace
list, clean noobs
