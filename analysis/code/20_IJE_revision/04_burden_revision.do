*==============================================================================*
* Projections and burden: intervals, extrapolation and worked example.
*  (1) Regional and global 95% intervals with one common draw of the IV
*      coefficient for every country: 10,000 draws beta ~ N(2.4614, 0.5798^2),
*      each draw applied to all countries, deaths and costs summed by region
*      and globally, 2.5th and 97.5th percentiles of the sums. Replaces the
*      sum of country-specific interval limits.
*  (2) Extrapolation: historical within-country exposure change 2000-2020 in
*      the estimation sample (D2020 - D2000, D = ln(PM2.5)/ln(1.1)); share of
*      the projection-sample population whose projected change lies outside
*      the observed range; global results with projected decreases capped at
*      the largest observed decrease.
*  (3) Worked example for one country.
* Same formulas as code/14_histPM_PI2020_ensemble/build_histPM_PI2020_burden.R:
*   d_eta = (beta*dD/100) / (p0*(1-p0)); p1 = invlogit(logit(p0) + d_eta)
*   PAF(p) = p(RR-1)/(1+p(RR-1)), RR = 1.28
*   avoided deaths = -[PAF(p1) - PAF(p0)] * deaths2050(15+)
*   saved costs = avoided deaths * employment * GDP per worker * 0.25
* Input: outputs/derived/pm25_country_scenario_figure_data.csv,
*        final_country_año_panel.dta
* Output: outputs/ije_revision/burden_commondraw_*.csv, extrapolation_*.csv,
*         worked_example.csv
* Reported in: Table 2 (intervals); Supplementary Table S12; Supplementary
*         Methods S7 (worked example).
* Run from the project root (analysis/).
*==============================================================================*
version 15.0
clear all
set more off
set seed 20261202

local beta = 2.461352
local sebeta = 0.579846
local rr = 1.28
local phi = 0.25
local ndraw = 10000

*------------------------------------------------------------------------------*
* (2a) historical within-country change, estimation sample
*------------------------------------------------------------------------------*
local climate   "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"
local socioecon "lnGDPpc deathr pop_urb"
use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' `socioecon' i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)
keep iso3 año lnpm25_10
bysort iso3 (año): gen double dD_2000_2020 = lnpm25_10[_N] - lnpm25_10[1] if año[1]==2000 & año[_N]==2020
bysort iso3: egen double dmax = max(lnpm25_10)
bysort iso3: egen double dmin = min(lnpm25_10)
gen double range_D = dmax - dmin
* second support measure: absolute deviation of
* D from its country mean, over all country-years (largest value, 95th pct)
bysort iso3: egen double dmean = mean(lnpm25_10)
gen double absdev = abs(lnpm25_10 - dmean)
quietly summarize absdev
local devmax = r(max)
_pctile absdev, p(95)
local devp95 = r(r1)
di "abs deviation of D from country mean: max " %6.2f `devmax' " p95 " %6.2f `devp95'
bysort iso3: keep if _n == 1
summarize dD_2000_2020 range_D, detail
quietly summarize dD_2000_2020
local hmin = r(min)
local hmax = r(max)
di "Historical 2000-2020 change in D: min " %6.2f `hmin' "  max " %6.2f `hmax'
gen double absdD = abs(dD_2000_2020)
_pctile absdD, p(95)
local hp95 = r(r1)
quietly summarize absdD
local habsmax = r(max)
di "abs change: max " %6.2f `habsmax' " p95 " %6.2f `hp95'
preserve
clear
set obs 1
gen double change_2000_2020_min = `hmin'
gen double change_2000_2020_max = `hmax'
gen double change_2000_2020_absmax = `habsmax'
gen double change_2000_2020_absp95 = `hp95'
gen double dev_from_country_mean_max = `devmax'
gen double dev_from_country_mean_p95 = `devp95'
export delimited using "outputs/ije_revision/extrapolation_support.csv", replace
restore

*------------------------------------------------------------------------------*
* country-scenario inputs
*------------------------------------------------------------------------------*
import delimited using "outputs/derived/pm25_country_scenario_figure_data.csv", varnames(1) case(lower) clear
keep if valid_for_burden == "TRUE"
keep scenario iso3 country_standard region_wb delta_x pi2020_prop deathtotal_2050 ///
    employment gdp_ppp pop_est avoidable_deaths_2050 pm25_obs_2020_ugm3 pm25_change_factor ///
    pm25_model_present_ugm3 pm25_model_future_ugm3 pi2050_prop
destring delta_x pi2020_prop deathtotal_2050 employment gdp_ppp pop_est avoidable_deaths_2050 ///
    pm25_obs_2020_ugm3 pm25_change_factor pm25_model_present_ugm3 pm25_model_future_ugm3 pi2050_prop, replace force
count
tab scenario

* point estimate reproduced
gen double p0 = pi2020_prop
gen double paf0 = p0*(`rr'-1)/(1+p0*(`rr'-1))
gen double p1 = invlogit(logit(p0) + ((`beta'*delta_x/100)/(p0*(1-p0))))
gen double av_pt = -((p1*(`rr'-1)/(1+p1*(`rr'-1))) - paf0)*deathtotal_2050
gen double chk = abs(av_pt - avoidable_deaths_2050)
summarize chk
gen double cost_factor = employment*gdp_ppp*`phi'

* (2b) extrapolation flags and capped exposure change
gen byte outside = (delta_x < `hmin') | (delta_x > `hmax')
gen byte below_min = delta_x < `hmin'
gen double dx_cap = max(delta_x, `hmin')
gen double p1c = invlogit(logit(p0) + ((`beta'*dx_cap/100)/(p0*(1-p0))))
gen double av_cap = -((p1c*(`rr'-1)/(1+p1c*(`rr'-1))) - paf0)*deathtotal_2050
gen double dpi_pt  = 100*(p1 - p0)
gen double dpi_cap = 100*(p1c - p0)

preserve
gen double pop_out = pop_est*outside
gen double pop_below = pop_est*below_min
gen n=1
collapse (sum) n outside below_min pop_out pop_below pop_est av_pt av_cap ///
    (min) dx_min=delta_x (max) dx_max=delta_x, by(scenario)
gen double share_pop_outside = 100*pop_out/pop_est
gen double share_pop_below = 100*pop_below/pop_est
gen double hist_min = `hmin'
gen double hist_max = `hmax'
gen double deaths_m = av_pt/1e6
gen double deaths_cap_m = av_cap/1e6
list scenario n outside below_min share_pop_outside share_pop_below dx_min dx_max hist_min hist_max deaths_m deaths_cap_m, clean noobs
export delimited using "outputs/ije_revision/extrapolation_summary.csv", replace
restore

* population-weighted mean change in inactivity, point and capped
preserve
collapse (mean) dpi_pt dpi_cap [aw=pop_est], by(scenario)
list, clean noobs
export delimited using "outputs/ije_revision/extrapolation_mean_change.csv", replace
restore

*------------------------------------------------------------------------------*
* (1) common-draw intervals (Mata)
*------------------------------------------------------------------------------*
encode scenario, gen(scen)
encode region_wb, gen(reg)
sort scen reg iso3
capture mata: mata drop q95()
mata:
real rowvector q95(real rowvector x)
{
    real colvector y
    real scalar n
    y = sort(x', 1); n = rows(y)
    return((y[max((1, ceil(0.025*n)))], y[ceil(0.975*n)]))
}
end
mata:
    p0  = st_data(., "p0")
    dx  = st_data(., "delta_x")
    dxc = st_data(., "dx_cap")
    D   = st_data(., "deathtotal_2050")
    cf  = st_data(., "cost_factor")
    w   = st_data(., "pop_est")
    sc  = st_data(., "scen")
    rg  = st_data(., "reg")
    rr  = strtoreal(st_local("rr"))
    nd  = strtoreal(st_local("ndraw"))
    b0  = strtoreal(st_local("beta"))
    b   = b0 :+ strtoreal(st_local("sebeta")) :* rnormal(1, nd, 0, 1)
    paf0 = p0:*(rr-1):/(1:+p0:*(rr-1))
    p1  = invlogit(logit(p0) :+ (dx*b/100):/(p0:*(1:-p0)))
    p1c = invlogit(logit(p0) :+ (dxc*b/100):/(p0:*(1:-p0)))
    AV  = -((p1:*(rr-1):/(1:+p1:*(rr-1))) :- paf0):*D
    AVc = -((p1c:*(rr-1):/(1:+p1c:*(rr-1))) :- paf0):*D
    CO  = AV:*cf
    DP  = 100*(p1 :- p0)
    DPc = 100*(p1c :- p0)
    // point estimates
    q1  = invlogit(logit(p0) :+ (dx*b0/100):/(p0:*(1:-p0)))
    q1c = invlogit(logit(p0) :+ (dxc*b0/100):/(p0:*(1:-p0)))
    av0 = -((q1:*(rr-1):/(1:+q1:*(rr-1))) :- paf0):*D
    avc0 = -((q1c:*(rr-1):/(1:+q1c:*(rr-1))) :- paf0):*D
    dp0 = 100*(q1 :- p0); dpc0 = 100*(q1c :- p0)
    S = uniqrows(sc); R = uniqrows(rg)
    res = J(0, 18, .)
    for (s=1; s<=rows(S); s++) {
        for (r=0; r<=rows(R); r++) {
            if (r==0) sel = (sc:==S[s])
            else      sel = (sc:==S[s]) :& (rg:==R[r])
            idx = selectindex(sel)
            ww = w[idx]/sum(w[idx])
            res = res \ (S[s], (r==0 ? 0 : R[r]), rows(idx),
                sum(av0[idx]), q95(colsum(AV[idx,.])),
                sum(av0[idx]:*cf[idx]), q95(colsum(CO[idx,.])),
                sum(dp0[idx]:*ww), q95(colsum(DP[idx,.]:*ww)),
                sum(avc0[idx]), q95(colsum(AVc[idx,.])),
                sum(dpc0[idx]:*ww), q95(colsum(DPc[idx,.]:*ww)))
        }
    }
    st_matrix("RES", res)
end
preserve
clear
svmat double RES
rename (RES1 RES2 RES3 RES4 RES5 RES6 RES7 RES8 RES9 RES10 RES11 RES12 RES13 RES14 RES15 RES16 RES17 RES18) ///
    (scen reg n deaths deaths_lo deaths_hi costs costs_lo costs_hi dpi dpi_lo dpi_hi ///
     deaths_cap deaths_cap_lo deaths_cap_hi dpi_cap dpi_cap_lo dpi_cap_hi)
tempfile R
save `R'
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
use `R', clear
merge m:1 scen using `SL', nogen keep(master match)
merge m:1 reg using `RL', nogen keep(master match)
replace region_wb = "Global" if reg == 0
foreach v in deaths deaths_lo deaths_hi deaths_cap deaths_cap_lo deaths_cap_hi {
    replace `v' = `v'/1e3
}
foreach v in costs costs_lo costs_hi {
    replace `v' = `v'/1e9
}
order scenario region_wb n
format deaths* %9.1f
format costs* dpi* %9.2f
list scenario region_wb n deaths deaths_lo deaths_hi costs costs_lo costs_hi, clean noobs
list scenario region_wb dpi dpi_lo dpi_hi deaths_cap deaths_cap_lo deaths_cap_hi dpi_cap dpi_cap_lo dpi_cap_hi if region_wb=="Global", clean noobs
export delimited using "outputs/ije_revision/burden_commondraw_by_region.csv", replace
restore

*------------------------------------------------------------------------------*
* (3) worked example
*------------------------------------------------------------------------------*
preserve
keep if inlist(iso3, "CHN", "IND", "POL", "ARG", "NGA")
gen double pm2050 = pm25_obs_2020_ugm3*pm25_change_factor
gen double logit_p0 = logit(p0)
gen double pp_linear = `beta'*delta_x
gen double d_eta = (pp_linear/100)/(p0*(1-p0))
gen double paf1 = p1*(`rr'-1)/(1+p1*(`rr'-1))
keep scenario iso3 country_standard pm25_obs_2020_ugm3 pm25_model_present_ugm3 pm25_model_future_ugm3 ///
    pm25_change_factor pm2050 delta_x pp_linear p0 logit_p0 d_eta p1 paf0 paf1 deathtotal_2050 av_pt
list, clean noobs
export delimited using "outputs/ije_revision/worked_example.csv", replace
restore
