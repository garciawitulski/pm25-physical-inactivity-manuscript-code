*==============================================================================*
* Tables and table fragments of the revised manuscript (Tables 1-2;
* Supplementary Tables S8, S9, S12 and S13), built from outputs/ije_revision.
* Other inputs: outputs/derived/pm25_country_scenario_figure_data.csv,
*   manuscript_IJE/submitted/tables/editable/Table1_IV_estimates.csv (written
*   by manuscript_IJE/submitted/tables/source/build_tables.R) and
*   manuscript_IJE/revised/tables/final/Table1_IV_estimates_template.tex.
* Writes, in manuscript_IJE/revised/:
*   tables/final/Table2_burden_by_region.tex      (full table, common-draw intervals)
*   tables/editable/Table2_burden_by_region.xlsx
*   tables/final/Table1_rows_trends.tex            (Panel C row)
*   tables/final/Table1_rows_adjustment.tex        (Panel C rows)
*   tables/final/Table1_panelE.tex                 (Panel D of the revised table)
*   tables/editable/Table1_IV_estimates.xlsx       (rows added to the submitted table)
*   tables/final/Table1_IV_estimates.tex           (template with the fragments inlined)
*   tables/editable/Tables_IJE_revised.xlsx        (Tables 1 and 2, one sheet each)
*   supplement/tables/TableS_further_sensitivity.tex
*   supplement/tables/TableS_survey_counts.tex
*   supplement/tables/TableS_burden_age.tex
*   supplement/tables/TableS_support_rows.tex
* Run from the project root (analysis/) after the other do-files of this
* folder (00_run_all.do runs it last).
*==============================================================================*
version 15.0
clear all
set more off
local R "manuscript_IJE/revised"
local O "outputs/ije_revision"
capture mkdir "`R'/supplement/tables"

* ---------------------------------------------------------------- helpers
* fnum: number -> string; d decimals; mode tex|xl; thin = thousands thin space
capture program drop fnum
program define fnum, rclass
    args x d mode thin
    * a negative value that rounds to zero is shown with one more decimal
    if `d' > 0 & round(abs(`x'), 10^(-`d')) == 0 & `x' < 0 local d = `d' + 1
    local a = round(abs(`x'), 10^(-`d'))
    local s = strtrim(string(`a', "%20.`d'f"))
    if "`thin'" == "thin" & `a' >= 10000 {
        local L = strlen("`s'")
        local sep = cond("`mode'" == "tex", "\,", uchar(8201))
        local s = substr("`s'", 1, `L'-3) + "`sep'" + substr("`s'", `L'-2, 3)
    }
    local neg = (`x' < 0) & (`a' > 0)
    if `neg' {
        if "`mode'" == "tex" local s = "\$-\$" + "`s'"
        else local s = uchar(8722) + "`s'"
    }
    return local s "`s'"
end
* ci: "est (lo to hi)"
capture program drop fci
program define fci, rclass
    args b lo hi d mode thin
    fnum `b' `d' `mode' `thin'
    local s1 "`r(s)'"
    fnum `lo' `d' `mode' `thin'
    local s2 "`r(s)'"
    fnum `hi' `d' `mode' `thin'
    local s3 "`r(s)'"
    return local s "`s1' (`s2' to `s3')"
end
* arfmt: "[ a,  b]" -> "a to b"; unbounded sets kept in words
capture program drop arfmt
program define arfmt, rclass
    args s mode
    local t = subinstr(subinstr(`"`s'"', "[", "", .), "]", "", .)
    if strpos(`"`t'"', "inf") {
        if `"`t'"' == "(-inf, +inf)" local out "Unbounded"
        else local out "Union of two unbounded intervals"
        return local s "`out'"
        exit
    }
    gettoken a b : t, parse(",")
    local b = subinstr("`b'", ",", "", 1)
    fnum `=real("`a'")' 2 `mode'
    local sa "`r(s)'"
    fnum `=real("`b'")' 2 `mode'
    local sb "`r(s)'"
    return local s "`sa' to `sb'"
end

*==============================================================================*
* TABLE 2
*==============================================================================*
* GDP share (Panel C), from the country-scenario file
import delimited using "outputs/derived/pm25_country_scenario_figure_data.csv", varnames(1) case(lower) clear
keep if valid_for_burden == "TRUE"
keep scenario region_wb saved_costs_2050 gdp_total
preserve
collapse (sum) saved_costs_2050 gdp_total, by(scenario)
gen region_wb = "Global"
tempfile g1
save `g1'
restore
collapse (sum) saved_costs_2050 gdp_total, by(scenario region_wb)
append using `g1'
gen double gdp_pct = 100*saved_costs_2050/gdp_total
keep scenario region_wb gdp_pct
tempfile gdp
save `gdp'

import delimited using "`O'/burden_commondraw_by_region.csv", varnames(1) case(lower) clear
merge 1:1 scenario region_wb using `gdp', nogen keep(master match)
gen byte ord = .
replace ord = 1 if region_wb == "Global"
replace ord = 2 if region_wb == "East Asia & Pacific"
replace ord = 3 if region_wb == "South Asia"
replace ord = 4 if region_wb == "Europe & Central Asia"
replace ord = 5 if region_wb == "North America"
replace ord = 6 if region_wb == "Sub-Saharan Africa"
replace ord = 7 if region_wb == "Latin America & Caribbean"
replace ord = 8 if region_wb == "Middle East & North Africa"
gen str40 label = ""
replace label = "Global total" if ord == 1
replace label = "East Asia and Pacific" if ord == 2
replace label = "South Asia" if ord == 3
replace label = "Europe and Central Asia" if ord == 4
replace label = "North America" if ord == 5
replace label = "Sub-Saharan Africa" if ord == 6
replace label = "Latin America and the Caribbean" if ord == 7
replace label = "Middle East and North Africa" if ord == 8
gen byte sc = cond(scenario == "RCP26", 1, cond(scenario == "RCP45", 2, 3))
* costs are in billions in the csv; table reports millions
foreach v in costs costs_lo costs_hi {
    replace `v' = `v'*1000
}
gen strL dt = ""
gen strL dx = ""
gen strL ct = ""
gen strL cx = ""
gen strL gt = ""
gen strL gx = ""
forvalues i = 1/`=_N' {
    fci `=deaths[`i']' `=deaths_lo[`i']' `=deaths_hi[`i']' 0 tex
    replace dt = "`r(s)'" in `i'
    fci `=deaths[`i']' `=deaths_lo[`i']' `=deaths_hi[`i']' 0 xl
    replace dx = "`r(s)'" in `i'
    fci `=costs[`i']' `=costs_lo[`i']' `=costs_hi[`i']' 0 tex thin
    replace ct = "`r(s)'" in `i'
    fci `=costs[`i']' `=costs_lo[`i']' `=costs_hi[`i']' 0 xl thin
    replace cx = "`r(s)'" in `i'
    fnum `=gdp_pct[`i']' 4 tex
    replace gt = "`r(s)'" in `i'
    fnum `=gdp_pct[`i']' 4 xl
    replace gx = "`r(s)'" in `i'
}
keep ord label n sc dt dx ct cx gt gx
reshape wide dt dx ct cx gt gx, i(ord label n) j(sc)
sort ord
list ord label n dt1 dt2 dt3, clean noobs
tempfile t2
save `t2'

* --- LaTeX
tempname fh
file open `fh' using "`R'/tables/final/Table2_burden_by_region.tex", write replace text
file write `fh' "\begin{table}[p]" _n "\centering" _n
file write `fh' "\caption{Projected annual deaths and productivity losses avoided at mid-century through changes in physical inactivity associated with scenario changes in fine particulate matter, by World Bank region}" _n
file write `fh' "\label{tab:burden}" _n "\footnotesize" _n "\setlength{\tabcolsep}{3pt}" _n
file write `fh' "\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}>{\raggedright\arraybackslash}p{3.9cm}cccc@{}}" _n
file write `fh' "\toprule" _n "Region & Countries & SSP1-2.6 & SSP2-4.5 & SSP5-8.5 \\" _n "\midrule" _n
foreach P in A B C {
    if "`P'" == "A" file write `fh' "\multicolumn{5}{@{}l}{\textit{Panel A. Avoided annual deaths attributable to physical inactivity, thousands (95\% interval)}} \\" _n
    if "`P'" == "B" file write `fh' "\addlinespace[0.35em]" _n "\multicolumn{5}{@{}l}{\textit{Panel B. Avoided productivity losses, constant 2021 PPP international dollars, millions (95\% interval)}} \\" _n
    if "`P'" == "C" file write `fh' "\addlinespace[0.35em]" _n "\multicolumn{5}{@{}l}{\textit{Panel C. Avoided productivity losses as a percentage of GDP}} \\" _n
    local v = cond("`P'" == "A", "dt", cond("`P'" == "B", "ct", "gt"))
    forvalues i = 1/`=_N' {
        local lab = label[`i']
        local nn = n[`i']
        local c1 = `v'1[`i']
        local c2 = `v'2[`i']
        local c3 = `v'3[`i']
        if `i' == 1 file write `fh' "\textbf{`lab'} & \textbf{`nn'} & `c1' & `c2' & `c3' \\" _n
        else file write `fh' "`lab' & `nn' & `c1' & `c2' & `c3' \\" _n
    }
}
file write `fh' "\bottomrule" _n "\end{tabular*}" _n "\par\smallskip" _n "\begin{minipage}{\textwidth}\scriptsize" _n
file write `fh' "Positive values are reductions and negative values are increases relative to a counterfactual in which physical-inactivity prevalence stays at its 2020 level. Estimates refer to the calendar year 2050 (exposure change 2015--2024 to 2040--2059, GFDL-ESM4) and are annual, not cumulative. Changes in prevalence were obtained by applying the main IV estimate (Table~\ref{tab:iv_main}) to each country's projected proportional change in PM\$_{2.5}\$, anchored to its 2020 prevalence with a logit-scale transformation. Deaths combine the change in the population attributable fraction (all-cause relative risk 1.28) with projected deaths at ages \$\geq\$15 years in 2050 (World Population Prospects 2024, medium variant). Productivity losses use the friction-cost method (3-month friction period) with 2018 employment-to-population ratios and 2022 GDP per employed person held fixed. Intervals reflect uncertainty in the IV coefficient only. They are the 2.5th and 97.5th percentiles of 10\,000 simulations in which one draw of the coefficient from its estimated sampling distribution was applied to every country before summing; all other inputs are fixed. Panel C divides Panel B by a fixed GDP denominator built from the same inputs, so its uncertainty is proportional to Panel B. Totals cover the 145 countries with complete inputs (92.7\% of the population of the projection geography) and are not extrapolated. GDP, gross domestic product; IV, instrumental variable; PPP, purchasing power parity; SSP, Shared Socioeconomic Pathway." _n
file write `fh' "\end{minipage}" _n "\end{table}" _n
file close `fh'

* --- xlsx
use `t2', clear
local nr = 3*_N + 3 + 3 + 2
clear
set obs 1
gen strL A = "Table 2. Projected annual deaths and productivity losses avoided at mid-century through changes in physical inactivity associated with scenario changes in fine particulate matter, by World Bank region"
gen strL B = ""
gen strL C = ""
gen strL D = ""
gen strL E = ""
tempfile x2
save `x2'
foreach row in blank header {
    use `x2', clear
    local k = _N + 1
    set obs `k'
    if "`row'" == "header" {
        replace A = "Region" in `k'
        replace B = "Countries" in `k'
        replace C = "SSP1-2.6" in `k'
        replace D = "SSP2-4.5" in `k'
        replace E = "SSP5-8.5" in `k'
    }
    save `x2', replace
}
foreach P in A B C {
    use `x2', clear
    local k = _N + 1
    set obs `k'
    if "`P'" == "A" replace A = "Panel A. Avoided annual deaths attributable to physical inactivity, thousands (95% interval)" in `k'
    if "`P'" == "B" replace A = "Panel B. Avoided productivity losses, constant 2021 PPP international dollars, millions (95% interval)" in `k'
    if "`P'" == "C" replace A = "Panel C. Avoided productivity losses as a percentage of GDP" in `k'
    save `x2', replace
    local v = cond("`P'" == "A", "dx", cond("`P'" == "B", "cx", "gx"))
    use `t2', clear
    keep label n `v'1 `v'2 `v'3
    rename (label `v'1 `v'2 `v'3) (A C D E)
    gen strL B = string(n)
    drop n
    tempfile blk
    save `blk'
    use `x2', clear
    append using `blk'
    save `x2', replace
}
use `x2', clear
local k = _N + 1
set obs `k'
local k = _N + 1
set obs `k'
replace A = "Positive values are reductions and negative values are increases relative to a counterfactual in which physical-inactivity prevalence stays at its 2020 level. Estimates refer to the calendar year 2050 (exposure change 2015-2024 to 2040-2059, GFDL-ESM4) and are annual, not cumulative. Changes in prevalence were obtained by applying the main IV estimate (Table 1) to each country's projected proportional change in PM2.5, anchored to its 2020 prevalence with a logit-scale transformation. Deaths combine the change in the population attributable fraction (all-cause relative risk 1.28) with projected deaths at ages 15 years or older in 2050 (World Population Prospects 2024, medium variant). Productivity losses use the friction-cost method (3-month friction period) with 2018 employment-to-population ratios and 2022 GDP per employed person held fixed. Intervals reflect uncertainty in the IV coefficient only. They are the 2.5th and 97.5th percentiles of 10" + uchar(8201) + "000 simulations in which one draw of the coefficient from its estimated sampling distribution was applied to every country before summing; all other inputs are fixed. Panel C divides Panel B by a fixed GDP denominator built from the same inputs, so its uncertainty is proportional to Panel B. Totals cover the 145 countries with complete inputs (92.7% of the population of the projection geography) and are not extrapolated. GDP, gross domestic product; IV, instrumental variable; PPP, purchasing power parity; SSP, Shared Socioeconomic Pathway." in `k'
order A B C D E
* export excel writes no variable names unless firstrow() is specified
export excel using "`R'/tables/editable/Table2_burden_by_region.xlsx", sheet("Table2_burden_by_region") sheetreplace

*==============================================================================*
* TABLE 1 fragments
*==============================================================================*
import delimited using "`O'/iv_additional_specs.csv", varnames(1) clear
tempfile s1
save `s1'
import delimited using "`O'/targeted_checks.csv", varnames(1) clear
tempfile s2
save `s2'

* Panel C row: country-specific trends
use `s1', clear
keep if spec == "Country-specific linear trends"
fci `=b[1]' `=ll[1]' `=ul[1]' 2 tex
local e1 "`r(s)'"
local f1 = string(kpf[1], "%4.1f")
local n1 = string(n[1], "%9.0f")
tempname fh
file open `fh' using "`R'/tables/final/Table1_rows_trends.tex", write replace text
file write `fh' "Country-specific linear trends\$^{\dagger}\$ & `e1' &  &  & `f1' & `n1' \\" _n
file close `fh'

* Panel C rows: adjustment for crude death rate and neighbouring GDP
use `s2', clear
file open `fh' using "`R'/tables/final/Table1_rows_adjustment.tex", write replace text
foreach pair in "Without crude death rate (reference)|Without crude death rate" ///
                "(A) Death rate in 2000 x year, replacing crude death rate|Crude death rate in 2000 \$\times\$ year" ///
                "(B) Main analysis + distance-weighted foreign GDP|Distance-weighted foreign GDP added\$^{\mathrm{e}}\$" {
    gettoken key lab : pair, parse("|")
    local lab = substr("`lab'", 2, .)
    local i = 0
    forvalues j = 1/`=_N' {
        if spec[`j'] == "`key'" local i = `j'
    }
    fci `=b[`i']' `=ll[`i']' `=ul[`i']' 2 tex
    local e "`r(s)'"
    local f = string(kpf[`i'], "%4.1f")
    local nn = string(n[`i'], "%9.0f")
    file write `fh' "`lab' & `e' &  &  & `f' & `nn' \\" _n
}
file close `fh'

* Panel E
use `s1', clear
file open `fh' using "`R'/tables/final/Table1_panelE.tex", write replace text
file write `fh' "\addlinespace[0.35em]" _n
file write `fh' "\multicolumn{6}{@{}l}{\textit{Panel D. First stage, reduced form and weak-instrument-robust confidence set, both sexes\$^{\mathrm{g}}\$}} \\" _n
file write `fh' " & First stage (SE) & Reduced form (SE) & Anderson--Rubin set & \$F\$ & \$N\$ \\" _n
foreach pair in "Main analysis|Main analysis" "Country-specific linear trends|Country-specific linear trends" ///
                "Excluding Europe and Central Asia|Excluding Europe and Central Asia" {
    gettoken key lab : pair, parse("|")
    local lab = substr("`lab'", 2, .)
    local i = 0
    forvalues j = 1/`=_N' {
        if spec[`j'] == "`key'" local i = `j'
    }
    fnum `=fs_b[`i']' 2 tex
    local a1 "`r(s)'"
    fnum `=fs_se[`i']' 2 tex
    local a2 "`r(s)'"
    fnum `=rf_b[`i']' 2 tex
    local c1 "`r(s)'"
    fnum `=rf_se[`i']' 2 tex
    local c2 "`r(s)'"
    arfmt "`=ar_set[`i']'" tex
    local ar "`r(s)'"
    local f = string(kpf[`i'], "%4.1f")
    local nn = string(n[`i'], "%9.0f")
    file write `fh' "`lab' & `a1' (`a2') & `c1' (`c2') & `ar' & `f' & `nn' \\" _n
}
file close `fh'

* Table 1 xlsx: rows added to the submitted table
* start from the submitted table (cell grid written by build_tables.R) so that
* reruns do not duplicate rows
import delimited using "manuscript_IJE/submitted/tables/editable/Table1_IV_estimates.csv", ///
    varnames(nonames) stringcols(_all) encoding("utf-8") bindquote(strict) delimiters(",") clear
rename (v1 v2 v3 v4 v5 v6) (A B C D E F)
gen double ord = _n
tempfile t1
save `t1'
* positions
local pRY = 0
local pTW = 0
local pWS = 0
forvalues j = 1/`=_N' {
    if strpos(A[`j'], "Region-specific year fixed effects") == 1 local pRY = ord[`j']
    if strpos(A[`j'], "Two-way clustering") == 1 local pTW = ord[`j']
    if A[`j'] == "Waste" local pWS = ord[`j']
}
di "positions: `pRY' `pTW' `pWS'"
* new rows
clear
set obs 9
gen double ord = .
foreach v in A B C D E F {
    gen strL `v' = ""
}
use `s1', clear
local i = 0
forvalues j = 1/`=_N' {
    if spec[`j'] == "Country-specific linear trends" local i = `j'
}
fci `=b[`i']' `=ll[`i']' `=ul[`i']' 2 xl
local tr_e "`r(s)'"
local tr_f = string(kpf[`i'], "%4.1f")
* panel E rows (xl)
local k = 0
foreach key in "Main analysis" "Country-specific linear trends" "Excluding Europe and Central Asia" {
    local ++k
    forvalues j = 1/`=_N' {
        if spec[`j'] == "`key'" local i = `j'
    }
    fnum `=fs_b[`i']' 2 xl
    local a1 "`r(s)'"
    fnum `=fs_se[`i']' 2 xl
    local a2 "`r(s)'"
    fnum `=rf_b[`i']' 2 xl
    local c1 "`r(s)'"
    fnum `=rf_se[`i']' 2 xl
    local c2 "`r(s)'"
    arfmt "`=ar_set[`i']'" xl
    local E`k'_fs "`a1' (`a2')"
    local E`k'_rf "`c1' (`c2')"
    local E`k'_ar "`r(s)'"
    local E`k'_f = string(kpf[`i'], "%4.1f")
    local E`k'_n = string(n[`i'], "%9.0f")
    local E`k'_lab "`key'"
}
use `s2', clear
local k = 0
foreach pair in "Without crude death rate (reference)|Without crude death rate" ///
                "(A) Death rate in 2000 x year, replacing crude death rate|Crude death rate in 2000 XTIMESX year" ///
                "(B) Main analysis + distance-weighted foreign GDP|Distance-weighted foreign GDP added (e)" {
    local ++k
    gettoken key lab : pair, parse("|")
    local lab = substr(`"`lab'"', 2, .)
    local lab = subinstr(`"`lab'"', "XTIMESX", uchar(215), .)
    forvalues j = 1/`=_N' {
        if spec[`j'] == "`key'" local i = `j'
    }
    fci `=b[`i']' `=ll[`i']' `=ul[`i']' 2 xl
    local D`k'_e "`r(s)'"
    local D`k'_f = string(kpf[`i'], "%4.1f")
    local D`k'_lab `"`lab'"'
}
clear
set obs 9
gen double ord = .
foreach v in A B C D E F {
    gen strL `v' = ""
}
replace ord = `pRY' + 0.5 in 1
replace A = "Country-specific linear trends " + uchar(8224) in 1
replace B = "`tr_e'" in 1
replace E = "`tr_f'" in 1
replace F = "3234" in 1
forvalues k = 1/3 {
    local r = `k' + 1
    replace ord = `pTW' + `k'/10 in `r'
    replace A = "`D`k'_lab'" in `r'
    replace B = "`D`k'_e'" in `r'
    replace E = "`D`k'_f'" in `r'
    replace F = "3234" in `r'
}
replace ord = `pWS' + 0.1 in 5
replace A = "Panel D. First stage, reduced form and weak-instrument-robust confidence set, both sexes (g)" in 5
replace ord = `pWS' + 0.2 in 6
replace B = "First stage (SE)" in 6
replace C = "Reduced form (SE)" in 6
replace D = "Anderson-Rubin set" in 6
replace E = "F" in 6
replace F = "N" in 6
forvalues k = 1/3 {
    local r = 6 + `k'
    replace ord = `pWS' + 0.2 + `k'/10 in `r'
    replace A = "`E`k'_lab'" in `r'
    replace B = "`E`k'_fs'" in `r'
    replace C = "`E`k'_rf'" in `r'
    replace D = "`E`k'_ar'" in `r'
    replace E = "`E`k'_f'" in `r'
    replace F = "`E`k'_n'" in `r'
}
append using `t1'
sort ord
* sector-specific instruments are reported in Supplementary Table S7
drop if inlist(A, "Agriculture", "Aviation", "Energy", "Industry", "Residential", "Transport", "Waste")
drop if strpos(A, "Panel D. Instrument built") == 1
* footnote markers in table order (e: foreign GDP row, f: region range row)
replace A = subinstr(A, "Excluding each other region in turn (range) (e)", "Excluding each other region in turn (range) (f)", 1)
* footnote: same text as the notes of tables/final/Table1_IV_estimates.tex
local last = _N
replace A = "Estimates with 95% confidence intervals. Exposure is annual population-weighted PM2.5 on a log scale divided by ln(1.1), so one unit corresponds to 10% higher PM2.5; the outcome is the age-standardised prevalence of physical inactivity (%). All models are estimated on country" + uchar(8211) + "years with country and year fixed effects, six meteorological covariates (temperature, precipitation, cloud cover, frost days, vapour pressure, wet days) and three socioeconomic covariates (log GDP per capita, crude death rate, urban population share), with standard errors clustered by country (154 clusters unless stated). (a) Kleibergen" + uchar(8211) + "Paap rk Wald F statistic for the excluded instrument(s); F < 10 is a conventional warning threshold for a weak instrument, and F" + uchar(8805) + "10 does not by itself guarantee valid conventional intervals. (b) Change in scaled log PM2.5 per one-unit higher log imported-pollution index, identical for the three outcomes. The index sums monthly emissions of four gaseous precursors (sulphur dioxide, nitrogen oxides, ammonia, non-methane volatile organic compounds) and two carbonaceous components (black and organic carbon) from all foreign countries, weighted by source" + uchar(8211) + "receptor distance and monthly wind alignment; domestic emissions are excluded. The Anderson" + uchar(8211) + "Rubin test of a null IV coefficient gave P < 0.001 for the main analysis and P = 0.002 for the directional instrument. (c) Distance-weighted foreign emissions in four fixed compass sectors, without monthly wind alignment (four instruments; Hansen P = 0.830). A third instrument set based on wind-direction counts by region was weak (F = 4.8) and is reported in Supplementary Table S4. (d) Separate models; no formal test compared strata. Region-specific year fixed effects replace year fixed effects; wind-condition controls add annual mean wind speed, the share of stagnant months (mean speed below 1 m/s) and the share of months with wind from 180" + uchar(176) + uchar(8211) + "360" + uchar(176) + "; two-way clustering uses 154 country and 21 year clusters. Country-specific linear trends interact country indicators with calendar year. Crude death rate in 2000 " + uchar(215) + " year replaces the annual crude death rate by its 2000 value interacted with year indicators. " + uchar(8224) + "Weak instrument (F < 10), so the conventional interval may be unreliable; Panel D gives the Anderson" + uchar(8211) + "Rubin set. Excluding Europe and Central Asia leaves 110 country clusters. (e) Logarithm of the GDP of foreign countries (192 countries with complete data for 2000" + uchar(8211) + "2020) weighted by the distance kernel of the instrument, 1/[1+(d/300 km)^2], added to both stages. (f) Range of point estimates, F statistics and sample sizes across six models, each excluding one of the other World Bank regions (112" + uchar(8211) + "152 country clusters). Sector-specific instruments are reported in Supplementary Table S7. (g) First stage, coefficient of the log imported-pollution index on scaled exposure; reduced form, coefficient of the same index on inactivity (percentage points); both with standard errors clustered by country. The Anderson" + uchar(8211) + "Rubin set contains the values of the IV coefficient not rejected at the 5% level and remains valid when the instrument is weak. GDP, gross domestic product; IV, instrumental variable; N, country" + uchar(8211) + "years; OLS, ordinary least squares; PM2.5, fine particulate matter with aerodynamic diameter " + uchar(8804) + "2.5 " + uchar(181) + "m; SE, standard error." in `last'
drop ord
export excel using "`R'/tables/editable/Table1_IV_estimates.xlsx", sheet("Table1_IV_estimates") sheetreplace

*==============================================================================*
* SUPPLEMENT tables
*==============================================================================*
* --- further sensitivity analyses
use `s2', clear
gen str20 src = "targeted"
append using `s1'
replace src = "specs" if src == ""
tempfile allspec
save `allspec'
import delimited using "`O'/survey_sensitivity.csv", varnames(1) clear
tempfile sv
save `sv'
import delimited using "`O'/iv_spatial_se.csv", varnames(1) clear
tempfile sp
save `sp'
import delimited using "`O'/survey_coverage_samples.csv", varnames(1) clear
keep if definition == "all" & inlist(sample, "ge1", "ge2")
assert _N == 2
tempfile sc
save `sc'

file open `fh' using "`R'/supplement/tables/TableS_further_sensitivity.tex", write replace text
file write `fh' "\begin{landscape}" _n "\begin{table}[p]" _n "\centering" _n
file write `fh' "\caption{Further sensitivity analyses of the main instrumental-variable estimate}" _n "\label{tab:further_sensitivity}" _n "\footnotesize" _n
file write `fh' "\begin{tabular}{>{\raggedright\arraybackslash}p{7.2cm}lllllr}" _n "\toprule" _n
file write `fh' "Specification & Estimate (95\% CI) & Anderson--Rubin set & First stage (SE) & Reduced form (SE) & KP \$F\$ & \$N\$ (countries) \\" _n "\midrule" _n
file write `fh' "\multicolumn{7}{@{}l}{\textit{Panel A. Adjustment for crude death rate and for economic change in neighbouring countries}} \\" _n
use `allspec', clear
foreach pair in "Main analysis (reference)|Main analysis" ///
                "Without crude death rate (reference)|Without crude death rate" ///
                "(A) Death rate in 2000 x year, replacing crude death rate|Crude death rate in 2000 \$\times\$ year instead of the annual rate" ///
                "(B) Main analysis + distance-weighted foreign GDP|Main analysis and distance-weighted foreign GDP" ///
                "(C) A and B together|Crude death rate in 2000 \$\times\$ year and distance-weighted foreign GDP" ///
                "PANELB|" ///
                "Rebuilt upwind index|Rebuilt imported-pollution index (upwind)" ///
                "Downwind index (wind rotated 180)|Downwind index (wind direction rotated by 180\textdegree)" {
    gettoken key lab : pair, parse("|")
    local lab = substr("`lab'", 2, .)
    if "`key'" == "PANELB" {
        file write `fh' "\addlinespace[0.15em]" _n "\multicolumn{7}{@{}l}{\textit{Panel B. Role of monthly wind alignment, indices rebuilt with the same code}} \\" _n
        continue
    }
    local i = 0
    forvalues j = 1/`=_N' {
        if spec[`j'] == "`key'" & `i' == 0 local i = `j'
    }
    fci `=b[`i']' `=ll[`i']' `=ul[`i']' 2 tex
    local e "`r(s)'"
    arfmt "`=ar_set[`i']'" tex
    local ar "`r(s)'"
    fnum `=fs_b[`i']' 2 tex
    local a1 "`r(s)'"
    fnum `=fs_se[`i']' 2 tex
    local a2 "`r(s)'"
    fnum `=rf_b[`i']' 2 tex
    local c1 "`r(s)'"
    fnum `=rf_se[`i']' 2 tex
    local c2 "`r(s)'"
    local f = string(kpf[`i'], "%4.1f")
    local nn = string(n[`i'], "%9.0f") + " (" + string(nclust[`i'], "%9.0f") + ")"
    file write `fh' "`lab' & `e' & `ar' & `a1' (`a2') & `c1' (`c2') & `f' & `nn' \\" _n
}
file write `fh' "\addlinespace[0.15em]" _n "\multicolumn{7}{@{}l}{\textit{Panel C. Countries with repeated comparable national surveys, country--years with a survey}} \\" _n
use `sv', clear
forvalues i = 1/`=_N' {
    local lab = cond(strpos(spec[`i'], "Survey") == 1, "Survey-based prevalence, ages 25--64, age-standardised", "WHO-modelled prevalence, same country--years")
    fci `=b[`i']' `=ll[`i']' `=ul[`i']' 2 tex
    local e "`r(s)'"
    arfmt "`=ar_set[`i']'" tex
    local ar "`r(s)'"
    fnum `=fs_b[`i']' 2 tex
    local a1 "`r(s)'"
    fnum `=fs_se[`i']' 2 tex
    local a2 "`r(s)'"
    fnum `=rf_b[`i']' 2 tex
    local c1 "`r(s)'"
    fnum `=rf_se[`i']' 2 tex
    local c2 "`r(s)'"
    local f = string(kpf[`i'], "%4.1f")
    local nn = string(n[`i'], "%9.0f") + " (" + string(nclust[`i'], "%9.0f") + ")"
    file write `fh' "`lab' & `e' & `ar' & `a1' (`a2') & `c1' (`c2') & `f' & `nn' \\" _n
}
file write `fh' "\addlinespace[0.15em]" _n "\multicolumn{7}{@{}l}{\textit{Panel D. Main estimate with standard errors allowing correlation between countries within a given distance}} \\" _n
use `sp', clear
forvalues i = 1/`=_N' {
    local cut = cutoff_km[`i']
    local lab = cond(`cut' == 0, "Clustering by country (distance 0 km)", "Countries within `cut' km")
    fci `=beta[`i']' `=ll[`i']' `=ul[`i']' 2 tex
    local e "`r(s)'"
    fnum `=se_dfadj[`i']' 2 tex
    file write `fh' "`lab' & `e' & --- & --- & --- & --- & 3234 (154) \\" _n
}
file write `fh' "\addlinespace[0.15em]" _n "\multicolumn{7}{@{}l}{\textit{Panel E. Main analysis in countries with survey years between 2000 and 2020, WHO-modelled prevalence in all years}} \\" _n
use `sc', clear
forvalues i = 1/`=_N' {
    local lab = cond(sample[`i'] == "ge1", "Countries with at least one survey year", "Countries with two or more survey years")
    fci `=b[`i']' `=lo[`i']' `=hi[`i']' 2 tex
    local e "`r(s)'"
    arfmt "`=arset[`i']'" tex
    local ar "`r(s)'"
    fnum `=fsb[`i']' 2 tex
    local a1 "`r(s)'"
    fnum `=fsse[`i']' 2 tex
    local a2 "`r(s)'"
    fnum `=rfb[`i']' 2 tex
    local c1 "`r(s)'"
    fnum `=rfse[`i']' 2 tex
    local c2 "`r(s)'"
    local f = string(kpf[`i'], "%4.1f")
    local nn = string(n[`i'], "%9.0f") + " (" + string(g[`i'], "%9.0f") + ")"
    file write `fh' "`lab' & `e' & `ar' & `a1' (`a2') & `c1' (`c2') & `f' & `nn' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{minipage}{0.98\linewidth}" _n
file write `fh' "\vspace{0.2em}\scriptsize\textit{Notes:} Estimates are percentage-point differences in physical inactivity associated with 10\% higher PM\$_{2.5}\$. All rows include country and year fixed effects and, unless stated, the covariates of the main analysis; standard errors are clustered by country except in Panel D. The Anderson--Rubin set contains the values of the IV coefficient not rejected at the 5\% level and remains valid when the instrument is weak; it is unbounded when the first stage cannot exclude a zero coefficient. First stage, coefficient of the instrument on scaled exposure; reduced form, coefficient of the instrument on inactivity. Panel A. Distance-weighted foreign GDP is the logarithm of the GDP of foreign countries (192 countries with complete data for 2000--2020) weighted by \$1/[1+(d/300\,\mathrm{km})^2]\$, added to both stages. Panel B. Both indices were rebuilt from the stored monthly emissions, distances, bearings and wind directions (Supplementary Methods~S5); the downwind index rotates each receptor's monthly wind direction by 180\textdegree. Panel C. National surveys from the survey data of the WHO estimates, with at least two survey years between 2000 and 2020 in the same country and questionnaire category; prevalence age-standardised over ages 25--64 with the WHO standard population. Panel D. Spatial heteroskedasticity- and autocorrelation-consistent standard errors in which the scores of countries whose centroids lie within the stated distance are correlated across all years; a distance of 0 km reproduces clustering by country. Panel E. The main analysis, with WHO-modelled prevalence in all years from 2000 to 2020, restricted to the countries with survey years in the survey data of the WHO estimates (all surveys, Supplementary Table~\ref{tab:survey_counts}). CI, confidence interval; GDP, gross domestic product; IV, instrumental variable; KP, Kleibergen--Paap rk Wald; PM\$_{2.5}\$, fine particulate matter with aerodynamic diameter \$\leq\$2.5~\textmu m; SE, standard error; WHO, World Health Organization." _n
file write `fh' "\end{minipage}" _n "\end{table}" _n "\end{landscape}" _n
file close `fh'

* --- survey counts
import delimited using "`O'/survey_counts.csv", varnames(1) clear
gen byte k = cond(n_years == 0, 0, cond(n_years == 1, 1, 2))
contract definition k
reshape wide _freq, i(k) j(definition) string
file open `fh' using "`R'/supplement/tables/TableS_survey_counts.tex", write replace text
file write `fh' "\begin{table}[p]" _n "\centering" _n "\caption{Survey years per country between 2000 and 2020 in the 154 countries of the estimation sample}" _n "\label{tab:survey_counts}" _n "\footnotesize" _n
file write `fh' "\begin{tabular}{lrr}" _n "\toprule" _n "Survey years, 2000--2020 & All surveys & National surveys \\" _n "\midrule" _n
forvalues i = 1/`=_N' {
    local lab = cond(k[`i'] == 0, "None", cond(k[`i'] == 1, "One", "Two or more"))
    local a = _freqall[`i']
    local b = _freqnational[`i']
    file write `fh' "`lab' & `a' & `b' \\" _n
}
file write `fh' "\midrule" _n "Countries & 154 & 154 \\" _n "\bottomrule" _n "\end{tabular}" _n "\begin{minipage}{0.80\linewidth}" _n
file write `fh' "\vspace{0.35em}\footnotesize\textit{Notes:} Distinct survey mid-years in the survey data underlying the WHO estimates (507 population-based surveys; data shared by the authors of the WHO estimates). National surveys exclude surveys with subnational or urban coverage. WHO, World Health Organization." _n
file write `fh' "\end{minipage}" _n "\end{table}" _n
file close `fh'

* --- burden with age- and sex-specific prevalence
import delimited using "`O'/burden_by_age.csv", varnames(1) clear
gen byte ord = .
replace ord = 1 if region_wb == "Global"
replace ord = 2 if region_wb == "East Asia & Pacific"
replace ord = 3 if region_wb == "South Asia"
replace ord = 4 if region_wb == "Europe & Central Asia"
replace ord = 5 if region_wb == "North America"
replace ord = 6 if region_wb == "Sub-Saharan Africa"
replace ord = 7 if region_wb == "Latin America & Caribbean"
replace ord = 8 if region_wb == "Middle East & North Africa"
gen str40 label = ""
replace label = "Global total" if ord == 1
replace label = "East Asia and Pacific" if ord == 2
replace label = "South Asia" if ord == 3
replace label = "Europe and Central Asia" if ord == 4
replace label = "North America" if ord == 5
replace label = "Sub-Saharan Africa" if ord == 6
replace label = "Latin America and the Caribbean" if ord == 7
replace label = "Middle East and North Africa" if ord == 8
gen byte sc = cond(scenario == "RCP26", 1, cond(scenario == "RCP45", 2, 3))
gen strL m = ""
gen strL a = ""
forvalues i = 1/`=_N' {
    fnum `=av_main[`i']' 0 tex
    replace m = "`r(s)'" in `i'
    fci `=deaths_age[`i']' `=deaths_age_lo[`i']' `=deaths_age_hi[`i']' 0 tex
    replace a = "`r(s)'" in `i'
}
keep ord label sc m a
reshape wide m a, i(ord label) j(sc)
sort ord
file open `fh' using "`R'/supplement/tables/TableS_burden_age.tex", write replace text
file write `fh' "\begin{landscape}" _n "\begin{table}[p]" _n "\centering" _n "\caption{Avoided annual deaths at mid-century with age- and sex-specific prevalence and mortality, by World Bank region}" _n "\label{tab:burden_age}" _n "\footnotesize" _n
file write `fh' "\begin{tabular}{lrlrlrl}" _n "\toprule" _n " & \multicolumn{2}{c}{SSP1-2.6} & \multicolumn{2}{c}{SSP2-4.5} & \multicolumn{2}{c}{SSP5-8.5} \\" _n
file write `fh' "\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}" _n "Region & Main & Age and sex specific (95\% interval) & Main & Age and sex specific (95\% interval) & Main & Age and sex specific (95\% interval) \\" _n "\midrule" _n
forvalues i = 1/`=_N' {
    local lab = label[`i']
    file write `fh' "`lab' & `=m1[`i']' & `=a1[`i']' & `=m2[`i']' & `=a2[`i']' & `=m3[`i']' & `=a3[`i']' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{minipage}{0.98\linewidth}" _n
file write `fh' "\vspace{0.35em}\footnotesize\textit{Notes:} Thousands of deaths per year in 2050; positive values are reductions relative to unchanged 2020 prevalence. Main, the calculation in Table~2 of the main text (age-standardised prevalence at ages \$\geq\$18 years applied to all deaths at ages \$\geq\$15 years). Age and sex specific, eight strata (men and women aged 15--59, 60--69, 70--79 and \$\geq\$80 years) with 2020 prevalence from the WHO Global Health Observatory (crude age-specific prevalence for 60--69, 70--79 and \$\geq\$80 years; crude prevalence at ages \$\geq\$18 years for 15--59 years, for which no age bands are published) and 2050 deaths from World Population Prospects 2024 by single year of age and sex. The same percentage-point change was applied on the logit scale of each stratum's prevalence. Intervals are the 2.5th and 97.5th percentiles of 10\,000 common draws of the IV coefficient. IV, instrumental variable; SSP, Shared Socioeconomic Pathway; WHO, World Health Organization." _n
file write `fh' "\end{minipage}" _n "\end{table}" _n "\end{landscape}" _n
file close `fh'

* --- support table rows (extrapolation)
import delimited using "`O'/extrapolation_summary.csv", varnames(1) clear
keep if scenario == "RCP26"
local hmin = hist_min[1]
local hmax = hist_max[1]
local nout = outside[1]
local shr = share_pop_outside[1]
import delimited using "`O'/extrapolation_summary.csv", varnames(1) clear
quietly summarize outside
local nout_all = r(sum)
import delimited using "`O'/burden_commondraw_by_region.csv", varnames(1) clear
keep if region_wb == "Global" & scenario == "RCP26"
fnum `hmin' 2 tex
local s_hmin "`r(s)'"
fnum `hmax' 2 tex
local s_hmax "`r(s)'"
fci `=deaths_cap[1]/1000' `=deaths_cap_lo[1]/1000' `=deaths_cap_hi[1]/1000' 2 tex
local s_dc "`r(s)'"
fci `=deaths[1]/1000' `=deaths_lo[1]/1000' `=deaths_hi[1]/1000' 2 tex
local s_d "`r(s)'"
fci `=dpi_cap[1]' `=dpi_cap_lo[1]' `=dpi_cap_hi[1]' 2 tex
local s_pc "`r(s)'"
fci `=dpi[1]' `=dpi_lo[1]' `=dpi_hi[1]' 2 tex
local s_p "`r(s)'"
local s_shr = string(`shr', "%4.1f")
file open `fh' using "`R'/supplement/tables/TableS_support_rows.tex", write replace text
file write `fh' "Range of within-country change in \$D\$ between 2000 and 2020 & `s_hmin' to `s_hmax' \\" _n
file write `fh' "Country--scenario cells with projected \$\Delta D\$ outside that range & `nout_all' (all SSP1-2.6) \\" _n
file write `fh' "Burden-sample population in those cells, SSP1-2.6 & `s_shr'\% \\" _n
file write `fh' "Annual deaths avoided, SSP1-2.6, millions (95\% interval) & `s_d' \\" _n
file write `fh' "\quad with projected decreases capped at the largest decrease observed during 2000--2020 & `s_dc' \\" _n
file write `fh' "Mean change in inactivity, SSP1-2.6, percentage points (95\% interval) & `s_p' \\" _n
file write `fh' "\quad with the same cap & `s_pc' \\" _n
file close `fh'
di as res "Tables written."

*==============================================================================*
* TABLE 1: inline the fragments into the table file
* (an \input inside a tabular cannot be followed by \addlinespace or
* \multicolumn, so the generated rows are copied into the table itself).
* Template: tables/final/Table1_IV_estimates_template.tex (submitted table
* with revised notes and one \input line per fragment).
*==============================================================================*
tempname fin fout fr
file open `fin' using "`R'/tables/final/Table1_IV_estimates_template.tex", read text
file open `fout' using "`R'/tables/final/Table1_IV_estimates.tex", write replace text
file read `fin' line
while r(eof) == 0 {
    local isinc = strpos(`"`macval(line)'"', "\input{../tables/final/Table1_")
    if `isinc' == 1 {
        local f = subinstr(subinstr(`"`macval(line)'"', "\input{../tables/final/", "", 1), "}", "", 1)
        file open `fr' using "`R'/tables/final/`f'", read text
        file read `fr' l2
        while r(eof) == 0 {
            file write `fout' `"`macval(l2)'"' _n
            file read `fr' l2
        }
        file close `fr'
    }
    else {
        file write `fout' `"`macval(line)'"' _n
    }
    file read `fin' line
}
file close `fin'
file close `fout'
di as res "Table 1 written with inlined rows."

*==============================================================================*
* All main tables in one editable file (one sheet per table)
*==============================================================================*
capture erase "`R'/tables/editable/Tables_IJE_revised.xlsx"
import excel using "`R'/tables/editable/Table1_IV_estimates.xlsx", allstring clear
export excel using "`R'/tables/editable/Tables_IJE_revised.xlsx", sheet("Table 1")
import excel using "`R'/tables/editable/Table2_burden_by_region.xlsx", allstring clear
export excel using "`R'/tables/editable/Tables_IJE_revised.xlsx", sheet("Table 2")
di as res "Tables_IJE_revised.xlsx written."
