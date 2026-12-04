*==============================================================================*
* Age- and sex-specific burden calculation.
* Main calculation (Table 2): both-sex age-standardised prevalence 18+ in
*   2020 applied to all deaths at ages 15+ in 2050.
* Age-specific calculation: 8 strata (men, women x 15-59, 60-69, 70-79, 80+).
*   Prevalence in 2020: WHO GHO crude age-specific prevalence by sex for
*   60-69, 70-79 and 80+ (NCD_PAA); for 15-59, the crude 18+ prevalence by
*   sex (NCD_PAC), as no younger age bands are published.
*   Deaths in 2050: WPP 2024 medium variant, by sex and single age, summed
*   into the same strata.
*   The projected change in each stratum applies the same percentage-point
*   change beta*dD on the logit scale of that stratum's baseline prevalence:
*   p1 = invlogit(logit(p0) + (beta*dD/100)/(p0*(1-p0))).
*   Avoided deaths = -sum_strata [PAF(p1) - PAF(p0)] * deaths2050, RR 1.28.
* Intervals: 10,000 common draws of beta (as in 04_burden_revision.do).
* Inputs: data_raw/WHO_GHO_NCD_PAA/NCD_PAA_NCD_PAC_2020_countries.csv,
*   data_raw/WPP2024_deaths/WPP2024_DeathsBySingleAgeSex_Medium_2050_countries.csv,
*   outputs/derived/pm25_country_scenario_figure_data.csv
* Output: outputs/ije_revision/burden_by_age.csv, burden_by_age_country.csv
* Reported in: Supplementary Table S13.
* Run from the project root (analysis/).
*==============================================================================*
version 15.0
clear all
set more off
set seed 20261202
local beta = 2.461352
local sebeta = 0.579846
local rr = 1.28
local ndraw = 10000

* --- prevalence 2020 by sex and age stratum
import delimited using "data_raw/WHO_GHO_NCD_PAA/NCD_PAA_NCD_PAC_2020_countries.csv", varnames(1) clear
keep if sex != "SEX_BTSX"
gen str1 sx = cond(sex == "SEX_MLE", "m", "f")
gen str5 grp = ""
replace grp = "a1559" if indicator == "NCD_PAC" & agegroup == "AGEGROUP_YEARS18-PLUS"
replace grp = "a6069" if indicator == "NCD_PAA" & agegroup == "AGEGROUP_YEARS60-69"
replace grp = "a7079" if indicator == "NCD_PAA" & agegroup == "AGEGROUP_YEARS70-79"
replace grp = "a80"   if indicator == "NCD_PAA" & agegroup == "AGEGROUP_YEARS80PLUS"
keep if grp != ""
gen double p = value/100
keep iso3 sx grp p
tempfile prev
save `prev'

* --- deaths 2050 by sex and age stratum (thousands -> persons)
import delimited using "data_raw/WPP2024_deaths/WPP2024_DeathsBySingleAgeSex_Medium_2050_countries.csv", ///
    varnames(1) clear
rename iso3_code iso3
keep iso3 agegrpstart deathmale deathfemale
keep if agegrpstart >= 15
gen str5 grp = "a1559"
replace grp = "a6069" if inrange(agegrpstart, 60, 69)
replace grp = "a7079" if inrange(agegrpstart, 70, 79)
replace grp = "a80"   if agegrpstart >= 80
collapse (sum) deathmale deathfemale, by(iso3 grp)
rename (deathmale deathfemale) (Dm Df)
reshape long D, i(iso3 grp) j(sx) string
replace D = D*1000
merge 1:1 iso3 grp sx using `prev', keep(master match)
tab _merge
drop _merge
tempfile strata
save `strata'

* --- country-scenario inputs (main projection)
import delimited using "outputs/derived/pm25_country_scenario_figure_data.csv", varnames(1) case(lower) clear
keep if valid_for_burden == "TRUE"
keep scenario iso3 region_wb delta_x pi2020_prop deathtotal_2050 avoidable_deaths_2050 pop_est
tempfile cs
save `cs'

* death totals: WPP 15+ summed here vs deathtotal_2050 in the main pipeline
use `strata', clear
collapse (sum) D, by(iso3)
merge 1:m iso3 using `cs', keep(using match)
gen double rel = D/deathtotal_2050 - 1
summarize rel, detail
list iso3 D deathtotal_2050 if abs(rel) > 0.01 & scenario == "RCP26", clean noobs

* strata x scenario
use `cs', clear
joinby iso3 using `strata', unmatched(master)
tab _merge
gen byte has_age = !missing(p) & !missing(D)
bysort scenario iso3: egen n_strata = total(has_age)
tab n_strata if scenario == "RCP26" & grp == "a80"
* deaths-weighted 2020 prevalence vs age-standardised prevalence
preserve
keep if n_strata == 8 & scenario == "RCP26"
gen double pD = p*D
collapse (sum) pD D (first) pi2020_prop region_wb, by(iso3)
gen double p_dw = pD/D
summarize p_dw pi2020_prop
gen double diff_pp = 100*(p_dw - pi2020_prop)
summarize diff_pp, detail
local dmean = r(mean)
local dmin = r(min)
local dmax = r(max)
local dn = r(N)
quietly count if diff_pp > 0
local dpos = r(N)
tempname fc
file open `fc' using "outputs/ije_revision/burden_by_age_prevalence_check.csv", write replace text
file write `fc' "quantity,value" _n
file write `fc' "countries,`dn'" _n
file write `fc' "countries where deaths-weighted prevalence exceeds age-standardised prevalence,`dpos'" _n
file write `fc' "mean difference (percentage points),`dmean'" _n
file write `fc' "smallest difference (percentage points),`dmin'" _n
file write `fc' "largest difference (percentage points),`dmax'" _n
file close `fc'
collapse (sum) pD D, by(region_wb)
gen double p_dw = 100*pD/D
list region_wb p_dw, clean noobs
restore

keep if n_strata == 8
encode scenario, gen(scen)
encode region_wb, gen(reg)
sort scen reg iso3 sx grp
* country index within scenario for aggregation
egen long cid = group(scen iso3)
mata:
    p0 = st_data(., "p")
    dx = st_data(., "delta_x")
    D  = st_data(., "D")
    sc = st_data(., "scen")
    rg = st_data(., "reg")
    rr = strtoreal(st_local("rr"))
    b0 = strtoreal(st_local("beta"))
    nd = strtoreal(st_local("ndraw"))
    b  = b0 :+ strtoreal(st_local("sebeta")) :* rnormal(1, nd, 0, 1)
    paf0 = p0:*(rr-1):/(1:+p0:*(rr-1))
    q1 = invlogit(logit(p0) :+ (dx*b0/100):/(p0:*(1:-p0)))
    av0 = -((q1:*(rr-1):/(1:+q1:*(rr-1))) :- paf0):*D
    p1 = invlogit(logit(p0) :+ (dx*b/100):/(p0:*(1:-p0)))
    AV = -((p1:*(rr-1):/(1:+p1:*(rr-1))) :- paf0):*D
    st_store(., st_addvar("double", "av_age"), av0)
    S = uniqrows(sc); R = uniqrows(rg)
    res = J(0, 5, .)
    for (s=1; s<=rows(S); s++) {
        for (r=0; r<=rows(R); r++) {
            if (r==0) sel = (sc:==S[s])
            else      sel = (sc:==S[s]) :& (rg:==R[r])
            idx = selectindex(sel)
            x = sort(colsum(AV[idx,.])', 1)
            res = res \ (S[s], (r==0 ? 0 : R[r]), sum(av0[idx]), x[ceil(0.025*nd)], x[ceil(0.975*nd)])
        }
    }
    st_matrix("RES", res)
end
* country-level comparison
preserve
collapse (sum) av_age (first) avoidable_deaths_2050 region_wb, by(scenario iso3)
gen double ratio = av_age/avoidable_deaths_2050
summarize ratio if abs(avoidable_deaths_2050) > 1000, detail
export delimited using "outputs/ije_revision/burden_by_age_country.csv", replace
collapse (sum) av_age avoidable_deaths_2050 (count) n = av_age, by(scenario)
gen double ratio = av_age/avoidable_deaths_2050
list, clean noobs
restore
* main-calculation totals on the same countries
preserve
keep scenario iso3 region_wb avoidable_deaths_2050
duplicates drop
collapse (sum) av_main = avoidable_deaths_2050, by(scenario region_wb)
tempfile mainreg
save `mainreg'
collapse (sum) av_main, by(scenario)
gen region_wb = "Global"
append using `mainreg'
tempfile mainall
save `mainall'
restore
preserve
keep scen scenario
duplicates drop
tempfile SL
save `SL'
restore
preserve
keep reg region_wb
duplicates drop
tempfile RL
save `RL'
clear
svmat double RES
rename (RES1 RES2 RES3 RES4 RES5) (scen reg deaths_age deaths_age_lo deaths_age_hi)
merge m:1 scen using `SL', nogen keep(master match)
merge m:1 reg using `RL', nogen keep(master match)
replace region_wb = "Global" if reg == 0
merge 1:1 scenario region_wb using `mainall', nogen keep(master match)
foreach v in deaths_age deaths_age_lo deaths_age_hi av_main {
    replace `v' = `v'/1e3
}
format deaths_age* av_main %9.1f
sort scenario reg
list scenario region_wb av_main deaths_age deaths_age_lo deaths_age_hi, clean noobs
export delimited using "outputs/ije_revision/burden_by_age.csv", replace
restore
