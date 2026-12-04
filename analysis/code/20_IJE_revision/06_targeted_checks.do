*==============================================================================*
* Two targeted checks of the main analysis, specifications fixed before
* estimation; all results are reported.
*  (A) Crude death rate as a possibly post-exposure covariate: the
*      contemporaneous crude death rate is replaced by the country's
*      2000 value interacted with year indicators (2001-2020), so that the
*      model adjusts for differential trends by baseline mortality without
*      conditioning on mortality that pollution may affect.
*  (B) Economic change in neighbouring countries: the log of
*      foreign GDP weighted by the instrument's distance kernel,
*      NGDP_it = ln( sum_{j != i} w_ij * GDP_jt ), w_ij = 1/(1+(d_ij/300)^2),
*      is added as a covariate in both stages. GDP_jt = GDP per capita (PPP,
*      constant 2011 international $) x population, from new_controls.dta
*      (Our World in Data series), for every country with a 3-letter ISO code
*      and complete data for 2000-2020 (balanced set of source countries).
*      Pair distances: outputs/ije_revision/pairs_distance_bearing.dta
*      (written by 01_build_downwind_index.do).
*  (C) A and B together.
* Each row: IV estimate, conventional 95% CI, Kleibergen-Paap F, first stage,
* reduced form, Anderson-Rubin 95% set (closed form, just-identified,
* cluster-robust by country), and the coefficient of NGDP where included.
* Output: outputs/ije_revision/targeted_checks.csv
* Reported in: Table 1, Panel C (three added rows); Supplementary Table S9,
*         Panel A.
* Run from the project root (analysis/). Requires ivreg2, ranktest, reghdfe.
*==============================================================================*
version 15.0
clear all
set more off
set matsize 2000

local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"

*------------------------------------------------------------------------------*
* (B) neighbour GDP index
*------------------------------------------------------------------------------*
use "new_controls.dta", clear
keep if strlen(iso_code) == 3 & substr(iso_code, 1, 4) != "OWID" & inrange(year, 2000, 2020)
gen double gdp = gdp_per_capita * population
bysort iso_code: egen n_ok = total(!missing(gdp))
keep if n_ok == 21
egen byte tagc = tag(iso_code)
count if tagc
keep iso_code year gdp
rename iso_code iso_j
tempfile gdp
save `gdp'

use "outputs/ije_revision/pairs_distance_bearing.dta", clear
keep iso_i iso_j w
joinby iso_j using `gdp'
gen double wg = w * gdp
collapse (sum) ngdp = wg (count) n_src = wg, by(iso_i year)
gen double lnngdp = ln(ngdp)
rename (iso_i year) (iso3 año)
summarize n_src lnngdp
tempfile ng
save `ng'

*------------------------------------------------------------------------------*
* panel, main sample, (A) baseline death rate x year
*------------------------------------------------------------------------------*
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' lnGDPpc deathr pop_urb i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
gen byte s_main = e(sample)
keep if s_main
bysort objectid: egen double deathr2000 = max(cond(año == 2000, deathr, .))
count if missing(deathr2000)
local drX ""
forvalues y = 2001/2020 {
    gen double dr2000_`y' = deathr2000 * (año == `y')
    local drX "`drX' dr2000_`y'"
}
merge 1:1 iso3 año using `ng', keep(master match) gen(_m_ng)
tab _m_ng
count if missing(lnngdp)
* within-country correlation of the neighbour-GDP index with the instrument
quietly reghdfe lnz_wind, absorb(objectid año) resid(rz)
quietly reghdfe lnngdp, absorb(objectid año) resid(rn)
corr rz rn

*------------------------------------------------------------------------------*
* Anderson-Rubin set (same function as in 02_iv_additional_specs.do)
*------------------------------------------------------------------------------*
quietly do "code/20_IJE_revision/_arset.do"

tempfile res
tempname pf
postfile `pf' str70 spec double(b se ll ul kpF fs_b fs_se rf_b rf_se ng_b ng_se) str60 ar_set ///
    double(N nclust) using `res', replace

capture program drop tspec
program define tspec
    args tag ctrls
    quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `ctrls' i.objectid i.año, ///
        partial(i.objectid i.año) cluster(objectid)
    local b  = _b[lnpm25_10]
    local se = _se[lnpm25_10]
    local F  = e(widstat)
    local N  = e(N)
    local G  = e(N_clust)
    local ngb = .
    local ngse = .
    capture local ngb = _b[lnngdp]
    capture local ngse = _se[lnngdp]
    tempvar ss ry rd rz
    gen byte `ss' = e(sample)
    quietly reghdfe lnpm25_10 lnz_wind `ctrls' if `ss', absorb(objectid año) vce(cluster objectid)
    local fsb = _b[lnz_wind]
    local fsse = _se[lnz_wind]
    quietly reghdfe PI0 lnz_wind `ctrls' if `ss', absorb(objectid año) vce(cluster objectid)
    local rfb = _b[lnz_wind]
    local rfse = _se[lnz_wind]
    quietly reghdfe PI0 `ctrls' if `ss', absorb(objectid año) resid(`ry')
    quietly reghdfe lnpm25_10 `ctrls' if `ss', absorb(objectid año) resid(`rd')
    quietly reghdfe lnz_wind `ctrls' if `ss', absorb(objectid año) resid(`rz')
    preserve
    quietly keep if `ss'
    sort objectid año
    mata: st_local("arset", arset("`ry'", "`rd'", "`rz'", "objectid", `rfse'))
    restore
    post $PF ("`tag'") (`b') (`se') (`b'-1.96*`se') (`b'+1.96*`se') (`F') ///
        (`fsb') (`fsse') (`rfb') (`rfse') (`ngb') (`ngse') ("`arset'") (`N') (`G')
    di as res "`tag': b=" %6.3f `b' " (" %6.3f `b'-1.96*`se' ", " %6.3f `b'+1.96*`se' ") F=" %5.1f `F' ///
        " FS=" %6.3f `fsb' " RF=" %6.3f `rfb' " NGDP=" %6.3f `ngb' " (se " %5.3f `ngse' ") AR: `arset' N=`N' G=`G'"
end
global PF `pf'

local base   "`climate' lnGDPpc deathr pop_urb"
local A      "`climate' lnGDPpc pop_urb `drX'"
local B      "`climate' lnGDPpc deathr pop_urb lnngdp"
local C      "`climate' lnGDPpc pop_urb `drX' lnngdp"
local nodr   "`climate' lnGDPpc pop_urb"

tspec "Main analysis (reference)"                                   "`base'"
tspec "Without crude death rate (reference)"                        "`nodr'"
tspec "(A) Death rate in 2000 x year, replacing crude death rate"   "`A'"
tspec "(B) Main analysis + distance-weighted foreign GDP"           "`B'"
tspec "(C) A and B together"                                        "`C'"
postclose `pf'

use `res', clear
export delimited using "outputs/ije_revision/targeted_checks.csv", replace
list spec b ll ul kpF fs_b rf_b ng_b ng_se ar_set N nclust, clean noobs
