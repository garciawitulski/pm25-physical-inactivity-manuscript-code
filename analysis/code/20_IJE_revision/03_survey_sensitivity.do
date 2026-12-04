*==============================================================================*
* Support from repeated surveys: survey years and a survey-based outcome.
* (a) Number of countries in the estimation sample with 0, 1 and >=2 survey
*     years during 2000-2020 (PinA survey list, Strain et al. 2024).
* (b) Survey-based outcome at the actual observation dates: for each national
*     survey, prevalence of insufficient activity age-standardised over ages
*     25-64 (WHO standard population, 5-year groups; each group takes the
*     prevalence of the survey age band containing its midpoint), averaging
*     men and women. Comparable repeated surveys: national coverage, both
*     sexes, ages 25-64 covered, and >=2 survey years 2000-2020 in the same
*     country with the same questionnaire category (GPAQ, IPAQ, Eurobarometer,
*     other); when a country has several such series, the one with most
*     survey years is kept. One observation per country-year.
*     The main IV specification is estimated on these country-years with the
*     survey outcome and, for comparison, with the WHO-modelled outcome.
* Input: data_raw/PinA_Strain2024/pina_dataset.csv, final_country_año_panel.dta
* Output: outputs/ije_revision/survey_counts.csv, survey_sensitivity.csv
* Reported in: Supplementary Table S8 (a); Supplementary Table S9, Panel C (b).
* Run from the project root (analysis/).
*==============================================================================*
version 15.0
clear all
set more off

local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"

* --- main estimation sample (country-years)
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)
tempfile panel
save `panel'
keep iso3
duplicates drop
tempfile cty
save `cty'

* --- survey rows
import delimited using "data_raw/PinA_Strain2024/pina_dataset.csv", varnames(1) clear stringcols(_all)
foreach v in midyear startage endage fail_meet_recs samplesize sex {
    destring `v', replace force
}
keep if inrange(midyear, 2000, 2020)
tempfile rows
save `rows'

* (a) survey years per country, all surveys and national-coverage surveys
foreach def in all national {
    use `rows', clear
    if "`def'" == "national" keep if coverage == "national"
    keep iso3 midyear
    duplicates drop
    bysort iso3: gen n_years = _N
    bysort iso3: keep if _n == 1
    keep iso3 n_years
    merge 1:1 iso3 using `cty', keep(using match) nogen
    replace n_years = 0 if missing(n_years)
    gen cat = cond(n_years == 0, "0", cond(n_years == 1, "1", ">=2"))
    di as res _n "Survey years per country, 2000-2020 (`def' surveys), 154 countries:"
    tab cat
    gen str10 definition = "`def'"
    tempfile c_`def'
    save `c_`def''
}
use `c_all', clear
append using `c_national'
export delimited using "outputs/ije_revision/survey_counts.csv", replace

* (b) age-standardised survey prevalence, ages 25-64
use `rows', clear
keep if coverage == "national"
* WHO standard population weights, 5-year groups 25-29 ... 60-64
local w25 7.93
local w30 7.61
local w35 7.15
local w40 6.59
local w45 6.04
local w50 5.37
local w55 4.55
local w60 3.72
tempfile std
local first 1
foreach a in 25 30 35 40 45 50 55 60 {
    preserve
    local mid = `a' + 2.5
    keep if startage <= `mid' & endage + 1 > `mid'
    gen agegrp = `a'
    gen wstd = `w`a''
    if `first' {
        save `std'
        local first 0
    }
    else {
        append using `std'
        save `std', replace
    }
    restore
}
use `std', clear
* one band per survey x sex x age group (if bands overlap, keep the narrowest);
* require all 8 groups for both sexes
gen bw = endage - startage
bysort survey sex agegrp (bw): keep if _n == 1
bysort survey sex: gen ng = _N
keep if ng == 8
bysort survey: gen nss = _N
keep if nss == 16
gen double pw = fail_meet_recs * wstd
collapse (sum) pw wstd (first) iso3 midyear questionnaire_cat, by(survey sex)
gen double p_sex = pw / wstd
collapse (mean) p_surv = p_sex (first) iso3 midyear questionnaire_cat, by(survey)
replace p_surv = 100 * p_surv
* one survey per country-year-questionnaire (average if several)
collapse (mean) p_surv (count) n_surv = p_surv, by(iso3 midyear questionnaire_cat)
* series with >=2 survey years; keep the longest series per country
bysort iso3 questionnaire_cat: gen n_yrs = _N
keep if n_yrs >= 2
bysort iso3: egen max_yrs = max(n_yrs)
keep if n_yrs == max_yrs
* tie: keep the alphabetically first questionnaire category
bysort iso3 (questionnaire_cat): gen str20 q1 = questionnaire_cat[1]
keep if questionnaire_cat == q1
drop q1 max_yrs
rename midyear año
merge 1:1 iso3 año using `panel', keep(match) nogen
bysort iso3: gen n_in = _N
keep if n_in >= 2
di as res _n "Survey sample: " _N " country-years, countries:"
egen byte tagc = tag(iso3)
count if tagc
tab questionnaire_cat if tagc
tab n_in if tagc
summarize p_surv PI0 n_in
corr p_surv PI0

* Anderson-Rubin set (same closed form as in 02_iv_additional_specs.do)
quietly do "code/20_IJE_revision/_arset.do"

tempfile res
tempname pf
postfile `pf' str60 spec double(b se ll ul kpF fs_b fs_se rf_b rf_se) str60 ar_set double(N nclust) using `res', replace
sort objectid año
foreach y in p_surv PI0 {
    ivreg2 `y' (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año, ///
        partial(i.objectid i.año) cluster(objectid)
    local b = _b[lnpm25_10]
    local se = _se[lnpm25_10]
    local F = e(widstat)
    local N = e(N)
    local G = e(N_clust)
    tempvar ss ry rd rz
    gen byte `ss' = e(sample)
    quietly reghdfe lnpm25_10 lnz_wind `climate' `socioecon' if `ss', absorb(objectid año) vce(cluster objectid) keepsingletons
    local fsb = _b[lnz_wind]
    local fsse = _se[lnz_wind]
    quietly reghdfe `y' lnz_wind `climate' `socioecon' if `ss', absorb(objectid año) vce(cluster objectid) keepsingletons
    local rfb = _b[lnz_wind]
    local rfse = _se[lnz_wind]
    quietly reghdfe `y' `climate' `socioecon' if `ss', absorb(objectid año) resid(`ry') keepsingletons
    quietly reghdfe lnpm25_10 `climate' `socioecon' if `ss', absorb(objectid año) resid(`rd') keepsingletons
    quietly reghdfe lnz_wind `climate' `socioecon' if `ss', absorb(objectid año) resid(`rz') keepsingletons
    preserve
    quietly keep if `ss'
    sort objectid año
    mata: st_local("arset", arset("`ry'", "`rd'", "`rz'", "objectid", `rfse'))
    restore
    di as res "`y': AR set `arset'"
    post `pf' ("`y'") (`b') (`se') (`b'-1.96*`se') (`b'+1.96*`se') (`F') (`fsb') (`fsse') (`rfb') (`rfse') ("`arset'") (`N') (`G')
}
postclose `pf'
use `res', clear
replace spec = "Survey-based prevalence (ages 25-64)" if spec == "p_surv"
replace spec = "WHO-modelled prevalence, same country-years" if spec == "PI0"
export delimited using "outputs/ije_revision/survey_sensitivity.csv", replace
list, clean noobs
