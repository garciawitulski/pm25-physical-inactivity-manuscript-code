*==============================================================================*
* Survey coverage samples: main IV specification (WHO-modelled
* outcome, all years 2000-2020) restricted by the number of survey years that
* each country has during 2000-2020 (outputs/ije_revision/survey_counts.csv,
* written by 03_survey_sensitivity.do; definitions "all" and "national").
* Samples: all countries of the main analysis; countries with at least one
* survey year; countries with two or more; and, for reference, countries with
* none and countries with exactly one.
* Input: final_country_año_panel.dta, outputs/ije_revision/survey_counts.csv
* Output: outputs/ije_revision/survey_coverage_samples.csv
* Reported in: Supplementary Table S9, Panel E (rows for all surveys with at
*         least one and with two or more survey years).
* Run from the project root (analysis/). Requires ivreg2, ranktest, reghdfe.
*==============================================================================*
version 15.0
clear all
set more off
quietly do "code/20_IJE_revision/_arset.do"

local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* --- survey years per country, wide by definition
import delimited using "outputs/ije_revision/survey_counts.csv", varnames(1) clear stringcols(_all)
destring n_years, replace
keep iso3 n_years definition
reshape wide n_years, i(iso3) j(definition) string
tempfile counts
save `counts'

use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)
merge m:1 iso3 using `counts', keep(master match)
tab _merge
assert _merge == 3
drop _merge

tempname pf
tempfile res
postfile `pf' str12 definition str40 sample double(b se lo hi kpf fsb fsse rfb rfse) str60 arset long(N G) ///
    using `res', replace

foreach def in all national {
    gen byte s_all  = 1
    gen byte s_ge1  = n_years`def' >= 1
    gen byte s_ge2  = n_years`def' >= 2
    gen byte s_none = n_years`def' == 0
    gen byte s_one  = n_years`def' == 1
    foreach s in all ge1 ge2 none one {
        capture noisily ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if s_`s', ///
            partial(i.objectid i.año) cluster(objectid)
        if _rc continue
        local b = _b[lnpm25_10]
        local se = _se[lnpm25_10]
        local kpf = e(widstat)
        local N = e(N)
        local G = e(N_clust)
        quietly reghdfe lnpm25_10 lnz_wind `climate' `socioecon' if s_`s', absorb(objectid año) vce(cluster objectid)
        local fsb = _b[lnz_wind]
        local fsse = _se[lnz_wind]
        quietly reghdfe PI0 lnz_wind `climate' `socioecon' if s_`s', absorb(objectid año) vce(cluster objectid)
        local rfb = _b[lnz_wind]
        local rfse = _se[lnz_wind]
        tempvar ry rd rz
        quietly reghdfe PI0 `climate' `socioecon' if s_`s', absorb(objectid año) resid(`ry')
        quietly reghdfe lnpm25_10 `climate' `socioecon' if s_`s', absorb(objectid año) resid(`rd')
        quietly reghdfe lnz_wind `climate' `socioecon' if s_`s', absorb(objectid año) resid(`rz')
        preserve
        quietly keep if s_`s' & !missing(`ry', `rd', `rz')
        sort objectid
        mata: st_local("arset", arset("`ry'", "`rd'", "`rz'", "objectid", `rfse'))
        restore
        post `pf' ("`def'") ("`s'") (`b') (`se') (`b' - 1.96*`se') (`b' + 1.96*`se') (`kpf') ///
            (`fsb') (`fsse') (`rfb') (`rfse') ("`arset'") (`N') (`G')
        di as txt "`def' `s': b=" %6.3f `b' " (" %6.3f `b' - 1.96*`se' " to " %6.3f `b' + 1.96*`se' ") F=" %6.1f `kpf' ///
            " FS=" %6.3f `fsb' " RF=" %6.3f `rfb' " AR: `arset' N=`N' G=`G'"
    }
    drop s_all s_ge1 s_ge2 s_none s_one
}
postclose `pf'
use `res', clear
list, noobs sep(5)
export delimited using "outputs/ije_revision/survey_coverage_samples.csv", replace
