************************************************************
* Script: projection_PM25_to_PI_annexstyle.do
* Purpose:
*   Compute projected changes in PI from PM2.5 deltas with
*   an Annex-style structure:
*     DeltaPI(c,s) = beta_hat * DeltaX(c,s)
*     PI_2050(c,s) = PI_2022(c) + DeltaPI(c,s)
************************************************************

version 15.0
clear all
set more off

*-----------------------------------------------------------*
* 0. Paths and user parameters                              *
*-----------------------------------------------------------*
local PMDIR "`c(pwd)'"
capture confirm file "`PMDIR'\code\00_config\load_pipeline_params.do"
if _rc {
    di as error "Run projection_PM25_to_PI_annexstyle.do from the PM2.5 repo root."
    exit 601
}
cd "`PMDIR'"
do "code/00_config/load_pipeline_params.do"
load_pm25_pipeline_params

local projdir "`PMDIR'\PM2.5 projections"
local outdir_derived "outputs/derived"
local outdir_tables  "outputs/tables/manuscript"

capture mkdir "outputs"
capture mkdir "outputs/derived"
capture mkdir "outputs/tables"
capture mkdir "outputs/tables/manuscript"

* Baseline year and preferred model coefficient (Model 5 monthly wind shift-share)
local year_base = real("$PM25_YEAR_BASE")
local beta_hat  = real("$PM25_BETA_PI0")
local beta_se   = real("$PM25_BETA_SE_PI0")
local outcome_var "$PM25_OUTCOME_VAR"

* Coefficients for global unweighted linear-combination table (preferred Model 5)
* PI0 uses beta_hat / beta_se above; PI1 and PI2 follow the same preferred IV
local beta_hat_PI1 = real("$PM25_BETA_PI1")
local beta_se_PI1  = real("$PM25_BETA_SE_PI1")
local beta_hat_PI2 = real("$PM25_BETA_PI2")
local beta_se_PI2  = real("$PM25_BETA_SE_PI2")

*-----------------------------------------------------------*
* 1. Load panel and detect year variable                    *
*-----------------------------------------------------------*
local panel_file "final_country_anio_panel.dta"
capture confirm file "`panel_file'"
if _rc {
    di as error "Panel file not found: `panel_file'"
    exit 601
}
di as text "Using panel file: `panel_file'"

use "`panel_file'", clear

* Detect year variable robustly
local yvar ""
capture confirm variable year
if !_rc local yvar "year"

if "`yvar'" == "" {
    unab allvars : _all
    foreach v of local allvars {
        capture confirm numeric variable `v'
        if !_rc {
            quietly summarize `v'
            if r(N) > 0 & r(min) >= 1990 & r(max) <= 2100 {
                capture levelsof `v', local(tmp_levels)
                if !_rc {
                    local k : word count `tmp_levels'
                    if `k' >= 10 & `k' <= 100 {
                        local yvar "`v'"
                        continue, break
                    }
                }
            }
        }
    }
}

if "`yvar'" == "" {
    di as error "Could not identify the year variable in panel data."
    exit 111
}
di as text "Using year variable: `yvar'"

*-----------------------------------------------------------*
* 2. Build country baseline (PI and PM2.5) at year_base    *
*-----------------------------------------------------------*
tempfile base_country pop_country region_defs region_members base_region
keep if `yvar' == `year_base'
keep iso3 `outcome_var' pm25_mean
replace iso3 = upper(iso3)
collapse (mean) `outcome_var' pm25_mean, by(iso3)
rename `outcome_var' PI_base_country
rename pm25_mean PM25_base_country
save "`base_country'", replace

*-----------------------------------------------------------*
* 2bis. Population weights from pop_est (country average)   *
*-----------------------------------------------------------*
use "PM25_PI_processed.dta", clear
keep iso_a3 pop_est
rename iso_a3 iso3
replace iso3 = upper(iso3)

capture confirm numeric variable pop_est
if _rc destring pop_est, replace force

collapse (mean) pop_total = pop_est, by(iso3)
drop if missing(iso3) | missing(pop_total) | pop_total <= 0
save "`pop_country'", replace

*-----------------------------------------------------------*
* 2ter. FASST regions metadata + member-country lists       *
*-----------------------------------------------------------*
clear
input str5 region_code int region_order str150 region_name strL member_list
"ARG" 1  "Argentina, Falklands and Uruguay" "ARG FLK URY"
"AUS" 2  "Australia" "AUS"
"AUT" 3  "Austria, Slovenia and Liechtenstein" "AUT SVN LIE"
"BLX" 4  "Belgium, Luxemburg and Netherlands" "BEL LUX NLD"
"BRA" 5  "Brazil" "BRA"
"BGR" 6  "Bulgaria" "BGR"
"RSEA" 7 "Cambodia, Laos and Myanmar" "KHM LAO MMR"
"CAN" 8  "Canada and Greenland" "CAN GRL"
"RCAM" 9 "Central America and Caribbean" "PAN NIC HND GTM SLV ANT KNA LCA VCT TTO TCA VIR BLZ AIA ATG ABW BHS BRB VGB CYM DMA CUB DOM GRD GLP HTI JAM MTQ MSR PRI CRI"
"CHL" 10 "Chile" "CHL"
"CHN" 11 "China, Hong Kong and Macao" "CHN HKG MAC"
"RCZ" 12 "Czech Republic and Slovakia" "CZE SVK"
"EAF" 13 "Eastern Africa" "CAF TCD SDN ETH SOM KEN UGA COD RWA TZA MDG ERI DJI COM BDI MUS REU SYC SSD"
"RUE" 14 "Eastern part of Russia" "RUE"
"EGY" 15 "Egypt" "EGY"
"FIN" 16 "Finland" "FIN"
"FRA" 17 "France and Andorra" "FRA AND"
"RFA" 18 "Germany" "DEU"
"GBR" 19 "Great Britain and Ireland" "GBR IRL GGY IMN JEY"
"GRC" 20 "Greece and Cyprus" "GRC CYP"
"GOLF" 21 "Gulf states" "BHR IRQ KWT OMN QAT SAU ARE YEM IRN"
"HUN" 22 "Hungary" "HUN"
"NDE" 23 "India, Maldives and Sri Lanka" "IND LKA MDV"
"IDN" 24 "Indonesia and East Timor" "IDN TLS"
"MEME" 25 "Israel, Jordan, Lebanon, Palestine Territories and Syria (Near East)" "ISR JOR PSE LBN SYR"
"ITA" 26 "Italy, Malta, San Marino and Monaco" "ITA VAT SMR MCO MLT"
"JPN" 27 "Japan" "JPN"
"KAZ" 28 "Kazachstan" "KAZ"
"MYS" 29 "Malaysia, Singapore and Brunei" "MYS SGP BRN"
"MEX" 30 "Mexico" "MEX"
"MON" 31 "Mongolia and North Korea" "MNG PRK"
"NOA" 32 "Morocco, Tunisia, Libya and Algeria" "MAR DZA ESH TUN LBY"
"NZL" 33 "New Zealand" "NZL"
"NOR" 34 "Norway, Iceland and Svalbard" "NOR ISL SJM"
"PAC" 35 "Pacific Islands and Papua New Guinea" "FJI NCL SLB VUT FSM GUM KIR MHL NRU MNP PLW NFK TKL ASM COK PYF NIU PCN TON TUV WLF WSM PNG"
"PHL" 36 "Philippines" "PHL"
"POL" 37 "Poland and Baltic states" "POL EST LVA LTU"
"RSA" 38 "Republic of South Africa, Swaziland and Lesotho" "ZAF SWZ LSO"
"RSAM" 39 "Rest South America" "BOL COL ECU GUF GUY PER SUR VEN PRY"
"RSAS" 40 "Rest of South Asia" "AFG BGD BTN NPL PAK"
"RIS" 41 "Rest of former Soviet Union" "KGZ TKM UZB TJK"
"ROM" 42 "Romania" "ROU"
"RUS" 43 "Russia, Armenia, Georgia and Azerbeijan" "RUS ARM GEO AZE"
"RCEU" 44 "Serbia, Montenegro, Macedonia and Albania (Rest of Central Europe)" "SCG MKD HRV BIH ALB SRB MNE"
"COR" 45 "South Korea" "KOR"
"SAF" 46 "Southern Africa (ex RSA)" "AGO NAM ZMB BWA ZWE MOZ MWI MYT"
"ESP" 47 "Spain and Portugal" "ESP PRT GIB"
"SWE" 48 "Sweden and Denmark" "SWE DNK FRO"
"CHE" 49 "Switzerland" "CHE"
"TWN" 50 "Taiwan" "TWN"
"THA" 51 "Thailand" "THA"
"TUR" 52 "Turkey" "TUR"
"UKR" 53 "Ukraine, Belarus and Moldovia" "BLR MDA UKR"
"USA" 54 "United States" "USA SPM BMU"
"VNM" 55 "Vietnam" "VNM"
"WAF" 56 "West Africa" "COG GAB GIN CMR NGA NER MLI BEN GHA BFA CIV SEN GMB GNB SLE LBR STP CPV SHN TGO GNQ MRT"
end
save "`region_defs'", replace

preserve
    keep region_code member_list
    split member_list, parse(" ")
    drop member_list
    reshape long member_list, i(region_code) j(member_pos)
    rename member_list iso3
    drop member_pos
    replace iso3 = upper(strtrim(iso3))
    drop if iso3 == ""
    duplicates drop region_code iso3, force
    save "`region_members'", replace
restore

* Build regional baseline as population-weighted mean across all members
use "`region_members'", clear
merge m:1 iso3 using "`base_country'", keep(master match) nogen
merge m:1 iso3 using "`pop_country'", keep(master match) nogen

gen valid_pi = !missing(PI_base_country) & !missing(pop_total) & pop_total > 0
gen valid_pm = !missing(PM25_base_country) & !missing(pop_total) & pop_total > 0

gen w_pi = pop_total if valid_pi
gen w_pm = pop_total if valid_pm
gen num_pi = PI_base_country * w_pi if valid_pi
gen num_pm = PM25_base_country * w_pm if valid_pm
gen one = 1

collapse (sum) n_members=one n_valid_pi=valid_pi n_valid_pm=valid_pm ///
    num_pi num_pm den_pi=w_pi den_pm=w_pm, by(region_code)

gen PI_base = num_pi / den_pi
gen PM25_base = num_pm / den_pm
gen has_base = !missing(PI_base) & !missing(PM25_base)
drop num_pi num_pm den_pi den_pm
save "`base_region'", replace

*-----------------------------------------------------------*
* 3. Stack PM2.5 projection CSVs                            *
*-----------------------------------------------------------*
tempfile allproj
clear
save "`allproj'", emptyok replace

local files ///
    delta_PM25_RCP26.csv ///
    delta_PM25_RCP45.csv ///
    delta_PM25_RCP85.csv

foreach f in `files' {
    import delimited using "`projdir'/`f'", varnames(1) encoding("UTF-8") clear
    gen source_file = "`f'"

    capture confirm numeric variable delta_pm25_pop_exposed_ugm3
    if _rc destring delta_pm25_pop_exposed_ugm3, replace force

    append using "`allproj'"
    save "`allproj'", replace
}

use "`allproj'", clear

*-----------------------------------------------------------*
* 3bis. Treat projection rows as 56 FASST regions           *
*-----------------------------------------------------------*
rename country region_code
replace region_code = upper(strtrim(region_code))
merge m:1 region_code using "`region_defs'", keep(master match) gen(_m_region)

*-----------------------------------------------------------*
* 4. Merge weighted baseline and compute projected PI change*
*-----------------------------------------------------------*
merge m:1 region_code using "`base_region'", keep(master match) gen(_m_base)
gen matched_base = (_m_region == 3 & _m_base == 3 & has_base == 1)
drop member_list has_base

preserve
    keep if matched_base == 0
    keep region_order region_code region_name scenario source_file delta_pm25_pop_exposed_ugm3 ///
        _m_region _m_base n_members n_valid_pi n_valid_pm
    sort region_order scenario
    export delimited using "PI_change_PM25_unmatched_projection_codes.csv", replace
restore

* PM2.5 implied by projection (using observed 2022 baseline)
gen PM25_proj = PM25_base + delta_pm25_pop_exposed_ugm3 if matched_base

* Validity flag for log transform
gen invalid_pm_proj = matched_base & (PM25_base <= 0 | PM25_proj <= 0)

* Delta in model regressor (lnpm25_10)
gen d_lnpm25_10 = .
replace d_lnpm25_10 = (ln(PM25_proj) - ln(PM25_base)) / ln(1.1) if matched_base & invalid_pm_proj == 0

* Annex-style PI change
gen dPI_pp = `beta_hat' * d_lnpm25_10

* 95% CI from coefficient uncertainty only
scalar b_lo = `beta_hat' - 1.96 * `beta_se'
scalar b_hi = `beta_hat' + 1.96 * `beta_se'

gen dPI_lo_tmp = b_lo * d_lnpm25_10
gen dPI_hi_tmp = b_hi * d_lnpm25_10
gen dPI_pp_ci_low  = cond(dPI_lo_tmp < dPI_hi_tmp, dPI_lo_tmp, dPI_hi_tmp)
gen dPI_pp_ci_high = cond(dPI_lo_tmp < dPI_hi_tmp, dPI_hi_tmp, dPI_lo_tmp)
drop dPI_lo_tmp dPI_hi_tmp

* Projected prevalence level
gen PI_proj = PI_base + dPI_pp
gen PI_proj_ci_low  = PI_base + dPI_pp_ci_low
gen PI_proj_ci_high = PI_base + dPI_pp_ci_high

* Metadata
gen base_year = `year_base'
gen beta_used = `beta_hat'
gen beta_se_used = `beta_se'
gen method_note = "Exact log change around observed 2022 PM2.5 baseline"

order region_order region_code region_name scenario source_file delta_pm25_pop_exposed_ugm3 ///
      PI_base PM25_base PM25_proj ///
      d_lnpm25_10 dPI_pp dPI_pp_ci_low dPI_pp_ci_high ///
      PI_proj PI_proj_ci_low PI_proj_ci_high ///
      matched_base invalid_pm_proj n_members n_valid_pi n_valid_pm _m_region _m_base ///
      base_year beta_used beta_se_used method_note
sort scenario region_order

save "PI_change_PM25_projections_long.dta", replace
export delimited using "PI_change_PM25_projections_long.csv", replace

tempfile abs_details_for_pairs abs_ref_for_pairs abs_scen_for_pairs
preserve
    keep if matched_base & invalid_pm_proj == 0
    keep region_order region_code region_name scenario PM25_base PM25_proj ///
         d_lnpm25_10 dPI_pp dPI_pp_ci_low dPI_pp_ci_high PI_base PI_proj
    save "`abs_details_for_pairs'", replace
restore

preserve
    use "`abs_details_for_pairs'", clear
    rename scenario ref_scenario
    rename PM25_proj PM25_ref
    rename d_lnpm25_10 d_lnpm25_10_ref
    rename dPI_pp dPI_pp_ref
    rename dPI_pp_ci_low dPI_pp_ci_low_ref
    rename dPI_pp_ci_high dPI_pp_ci_high_ref
    rename PI_proj PI_proj_ref
    keep region_order region_code region_name ref_scenario PM25_base PI_base ///
         PM25_ref d_lnpm25_10_ref dPI_pp_ref dPI_pp_ci_low_ref ///
         dPI_pp_ci_high_ref PI_proj_ref
    save "`abs_ref_for_pairs'", replace
restore

preserve
    use "`abs_details_for_pairs'", clear
    rename scenario scen_scenario
    rename PM25_proj PM25_scen_abs
    rename d_lnpm25_10 d_lnpm25_10_scen_abs
    rename dPI_pp dPI_pp_scen_abs
    rename dPI_pp_ci_low dPI_pp_ci_low_scen_abs
    rename dPI_pp_ci_high dPI_pp_ci_high_scen_abs
    rename PI_proj PI_proj_scen_abs
    keep region_code scen_scenario PM25_scen_abs d_lnpm25_10_scen_abs ///
         dPI_pp_scen_abs dPI_pp_ci_low_scen_abs dPI_pp_ci_high_scen_abs ///
         PI_proj_scen_abs
    save "`abs_scen_for_pairs'", replace
restore

*-----------------------------------------------------------*
* 5. Scenario-specific exports (long format)                *
*-----------------------------------------------------------*
preserve
    keep if matched_base & invalid_pm_proj == 0
    keep region_order region_code region_name scenario dPI_pp dPI_pp_ci_low dPI_pp_ci_high PI_proj
    keep if inlist(scenario, "RCP26", "RCP45", "RCP85")

    gen scenario_order = .
    replace scenario_order = 1 if scenario == "RCP26"
    replace scenario_order = 2 if scenario == "RCP45"
    replace scenario_order = 3 if scenario == "RCP85"
    gen scenario_label = scenario
    replace scenario_label = "RCP2.6" if scenario == "RCP26"
    replace scenario_label = "RCP4.5" if scenario == "RCP45"
    replace scenario_label = "RCP8.5" if scenario == "RCP85"

    sort region_order scenario_order
    export delimited using "PI_change_PM25_main_scenarios_long.csv", replace

    * Region-level LaTeX longtable (Annex-style)
    tempname fh fh_annex
    quietly count
    local n_rows_main = r(N)
    bysort region_order: gen __tag_region = (_n == 1)
    quietly count if __tag_region
    local n_regions_main = r(N)
    drop __tag_region

    file open `fh' using "Table_PM25_PI_projection_main.tex", write replace
    file open `fh_annex' using "outputs\\tables\\manuscript\\Table_PM25_PI_projection_main_annex.tex", write replace
    file write `fh' "\documentclass{article}" _n
    file write `fh' "\usepackage{booktabs}" _n
    file write `fh' "\usepackage{array}" _n
    file write `fh' "\usepackage{geometry}" _n
    file write `fh' "\usepackage{longtable}" _n
    file write `fh' "\usepackage{pdflscape}" _n
    file write `fh' "\geometry{margin=2.5cm}" _n
    file write `fh' "\begin{document}" _n
    file write `fh' "\begin{landscape}" _n
    file write `fh' "\footnotesize" _n
    file write `fh' "\renewcommand{\arraystretch}{1.05}" _n
    file write `fh' "\setlength{\LTleft}{0pt}" _n
    file write `fh' "\setlength{\LTright}{0pt}" _n
    file write `fh' "\begin{longtable}{>{\raggedright\arraybackslash}p{7.2cm}>{\raggedright\arraybackslash}p{1.8cm}>{\raggedleft\arraybackslash}p{1.7cm}>{\raggedleft\arraybackslash}p{3.0cm}>{\raggedleft\arraybackslash}p{1.8cm}}" _n
    file write `fh' "\caption{Projected change in physical inactivity from PM2.5 scenarios (56 FASST regions)}\\\\" _n
    file write `fh' "\toprule" _n
    file write `fh' "Region & Scenario & \(\Delta PI\) (pp) & 95\% CI & Projected PI in 2050 (\%) \\\\" _n
    file write `fh' "\midrule" _n
    file write `fh' "\endfirsthead" _n
    file write `fh' "\toprule" _n
    file write `fh' "Region & Scenario & \(\Delta PI\) (pp) & 95\% CI & Projected PI in 2050 (\%) \\\\" _n
    file write `fh' "\midrule" _n
    file write `fh' "\endhead" _n
    file write `fh' "\midrule" _n
    file write `fh' "\multicolumn{5}{r}{\footnotesize Continued on next page} \\\\" _n
    file write `fh' "\endfoot" _n
    file write `fh' "\bottomrule" _n
    file write `fh' "\endlastfoot" _n

    file write `fh_annex' "\begin{landscape}" _n
    file write `fh_annex' "\begin{center}" _n
    file write `fh_annex' "\setlength{\tabcolsep}{3pt}" _n
    file write `fh_annex' "\renewcommand{\arraystretch}{0.90}" _n
    file write `fh_annex' "\scriptsize" _n
    file write `fh_annex' "\setlength{\LTleft}{0pt plus 1fil}" _n
    file write `fh_annex' "\setlength{\LTright}{0pt plus 1fil}" _n
    file write `fh_annex' "\begin{longtable}{>{\raggedright\arraybackslash}p{6.8cm}>{\raggedright\arraybackslash}p{1.8cm}>{\raggedleft\arraybackslash}p{1.7cm}>{\raggedleft\arraybackslash}p{2.8cm}>{\raggedleft\arraybackslash}p{2.3cm}}" _n
    file write `fh_annex' "\caption{Projected change in physical inactivity across PM\$_{2.5}\$ scenarios in 56 FASST regions}" _n
    file write `fh_annex' "\label{tab:pm25_projection_main_annex}\\\\" _n
    file write `fh_annex' "\toprule" _n
    file write `fh_annex' "Region & Scenario & \(\Delta PI\) (pp) & 95\% CI & Projected PI in 2050 (\%) \\\\" _n
    file write `fh_annex' "\midrule" _n
    file write `fh_annex' "\endfirsthead" _n
    file write `fh_annex' "\toprule" _n
    file write `fh_annex' "Region & Scenario & \(\Delta PI\) (pp) & 95\% CI & Projected PI in 2050 (\%) \\\\" _n
    file write `fh_annex' "\midrule" _n
    file write `fh_annex' "\endhead" _n
    file write `fh_annex' "\midrule" _n
    file write `fh_annex' "\multicolumn{5}{r}{\scriptsize Continued on next page} \\\\" _n
    file write `fh_annex' "\endfoot" _n
    file write `fh_annex' "\bottomrule" _n
    file write `fh_annex' "\endlastfoot" _n

    levelsof region_order, local(regions_main)
    foreach r of local regions_main {
        quietly levelsof region_name if region_order==`r', local(rname) clean
        local rname_clean = subinstr("`rname'", "&", "\&", .)
        local rname_clean = subinstr("`rname_clean'", "_", "\_", .)
        local region_cell "`rname_clean'"

        foreach sc in RCP26 RCP45 RCP85 {
            quietly summarize dPI_pp if region_order==`r' & scenario=="`sc'", meanonly
            local b = r(mean)
            quietly summarize dPI_pp_ci_low if region_order==`r' & scenario=="`sc'", meanonly
            local l = r(mean)
            quietly summarize dPI_pp_ci_high if region_order==`r' & scenario=="`sc'", meanonly
            local u = r(mean)
            quietly summarize PI_proj if region_order==`r' & scenario=="`sc'", meanonly
            local p = r(mean)

            local sb  : display %7.3f `b'
            local sl  : display %7.3f `l'
            local su  : display %7.3f `u'
            local sp  : display %7.3f `p'
            local sb = trim("`sb'")
            local sl = trim("`sl'")
            local su = trim("`su'")
            local sp = trim("`sp'")

            local scen_lbl = "`sc'"
            if "`sc'" == "RCP26" local scen_lbl "RCP2.6"
            if "`sc'" == "RCP45" local scen_lbl "RCP4.5"
            if "`sc'" == "RCP85" local scen_lbl "RCP8.5"

            file write `fh' "`region_cell' & `scen_lbl' & `sb' & [`sl', `su'] & `sp' \\\\" _n
            file write `fh_annex' "`region_cell' & `scen_lbl' & `sb' & [`sl', `su'] & `sp' \\\\" _n
            local region_cell ""
        }
        file write `fh' "\addlinespace[0.2em]" _n
        file write `fh_annex' "\addlinespace[0.2em]" _n
    }

    file write `fh' "\midrule" _n
    file write `fh' "\multicolumn{5}{l}{\footnotesize Notes: \(\Delta PI\) is in percentage points; \(PI_{2050}\) is projected prevalence. 95\% CI from coefficient uncertainty only. Rows = `n_rows_main'; regions = `n_regions_main'.}" _n
    file write `fh' "\end{longtable}" _n
    file write `fh' "\end{landscape}" _n
    file write `fh' "\end{document}" _n
    file close `fh'
    file write `fh_annex' "\end{longtable}" _n
    file write `fh_annex' "\begin{minipage}{0.97\linewidth}" _n
    file write `fh_annex' "\vspace{0.35em}" _n
    file write `fh_annex' "\scriptsize\textit{Notes:} \(\Delta PI\) is reported in percentage points. The last column reports projected physical inactivity prevalence in 2050 under each PM\$_{2.5}\$ scenario. Confidence intervals propagate uncertainty from the benchmark IV coefficient only. Rows = `n_rows_main'; regions = `n_regions_main'." _n
    file write `fh_annex' "\end{minipage}" _n
    file write `fh_annex' "\end{center}" _n
    file write `fh_annex' "\end{landscape}" _n
    file close `fh_annex'
restore

*-----------------------------------------------------------*
* 5bis. Pairwise comparisons from absolute 2050 scenarios   *
*      Convention: second scenario - first scenario         *
*      Positive = more PI under the dirtier scenario        *
*-----------------------------------------------------------*
preserve
    keep if matched_base & invalid_pm_proj == 0
    keep region_order region_code region_name scenario d_lnpm25_10
    keep if inlist(scenario, "RCP26", "RCP45", "RCP85")
    reshape wide d_lnpm25_10, i(region_order region_code region_name) j(scenario) string

    gen d_lnpm25_10S26v45 = d_lnpm25_10RCP45 - d_lnpm25_10RCP26
    gen d_lnpm25_10S26v85 = d_lnpm25_10RCP85 - d_lnpm25_10RCP26
    gen d_lnpm25_10S45v85 = d_lnpm25_10RCP85 - d_lnpm25_10RCP45

    gen dPI_ppS26v45 = `beta_hat' * d_lnpm25_10S26v45
    gen dPI_ppS26v85 = `beta_hat' * d_lnpm25_10S26v85
    gen dPI_ppS45v85 = `beta_hat' * d_lnpm25_10S45v85

    gen tmp_lo = b_lo * d_lnpm25_10S26v45
    gen tmp_hi = b_hi * d_lnpm25_10S26v45
    gen dPI_pp_ci_lowS26v45  = cond(tmp_lo < tmp_hi, tmp_lo, tmp_hi)
    gen dPI_pp_ci_highS26v45 = cond(tmp_lo < tmp_hi, tmp_hi, tmp_lo)
    drop tmp_lo tmp_hi

    gen tmp_lo = b_lo * d_lnpm25_10S26v85
    gen tmp_hi = b_hi * d_lnpm25_10S26v85
    gen dPI_pp_ci_lowS26v85  = cond(tmp_lo < tmp_hi, tmp_lo, tmp_hi)
    gen dPI_pp_ci_highS26v85 = cond(tmp_lo < tmp_hi, tmp_hi, tmp_lo)
    drop tmp_lo tmp_hi

    gen tmp_lo = b_lo * d_lnpm25_10S45v85
    gen tmp_hi = b_hi * d_lnpm25_10S45v85
    gen dPI_pp_ci_lowS45v85  = cond(tmp_lo < tmp_hi, tmp_lo, tmp_hi)
    gen dPI_pp_ci_highS45v85 = cond(tmp_lo < tmp_hi, tmp_hi, tmp_lo)
    drop tmp_lo tmp_hi

    rename d_lnpm25_10S26v45 d_lnpm25_10_S26v45
    rename d_lnpm25_10S26v85 d_lnpm25_10_S26v85
    rename d_lnpm25_10S45v85 d_lnpm25_10_S45v85
    rename dPI_ppS26v45 dPI_pp_S26v45
    rename dPI_ppS26v85 dPI_pp_S26v85
    rename dPI_ppS45v85 dPI_pp_S45v85
    rename dPI_pp_ci_lowS26v45 dPI_pp_ci_low_S26v45
    rename dPI_pp_ci_lowS26v85 dPI_pp_ci_low_S26v85
    rename dPI_pp_ci_lowS45v85 dPI_pp_ci_low_S45v85
    rename dPI_pp_ci_highS26v45 dPI_pp_ci_high_S26v45
    rename dPI_pp_ci_highS26v85 dPI_pp_ci_high_S26v85
    rename dPI_pp_ci_highS45v85 dPI_pp_ci_high_S45v85

    reshape long d_lnpm25_10_ dPI_pp_ dPI_pp_ci_low_ dPI_pp_ci_high_, i(region_order region_code region_name) j(pair_scenario) string
    rename d_lnpm25_10_ d_lnpm25_10
    rename dPI_pp_ dPI_pp
    rename dPI_pp_ci_low_ dPI_pp_ci_low
    rename dPI_pp_ci_high_ dPI_pp_ci_high

    gen pair_order = .
    replace pair_order = 1 if pair_scenario == "S26v85"
    replace pair_order = 2 if pair_scenario == "S26v45"
    replace pair_order = 3 if pair_scenario == "S45v85"
    gen pair_label = pair_scenario
    replace pair_label = "RCP8.5 âˆ’ RCP2.6" if pair_scenario == "S26v85"
    replace pair_label = "RCP4.5 âˆ’ RCP2.6" if pair_scenario == "S26v45"
    replace pair_label = "RCP8.5 âˆ’ RCP4.5" if pair_scenario == "S45v85"

    sort region_order pair_order
    export delimited using "PI_change_PM25_pairwise_from_main_scenarios_long.csv", replace

    * Region-level LaTeX longtable for pairwise scenario comparisons
    tempname fh_pair fh_pair_annex
    quietly count
    local n_rows_pair = r(N)
    bysort region_order: gen __tag_region_pair = (_n == 1)
    quietly count if __tag_region_pair
    local n_regions_pair = r(N)
    drop __tag_region_pair

    file open `fh_pair' using "Table_PM25_PI_projection_pairwise_frommain.tex", write replace
    file open `fh_pair_annex' using "outputs\\tables\\manuscript\\Table_PM25_PI_projection_pairwise_annex.tex", write replace
    file write `fh_pair' "\documentclass{article}" _n
    file write `fh_pair' "\usepackage{booktabs}" _n
    file write `fh_pair' "\usepackage{array}" _n
    file write `fh_pair' "\usepackage{geometry}" _n
    file write `fh_pair' "\usepackage{longtable}" _n
    file write `fh_pair' "\usepackage{pdflscape}" _n
    file write `fh_pair' "\geometry{margin=2.5cm}" _n
    file write `fh_pair' "\begin{document}" _n
    file write `fh_pair' "\begin{landscape}" _n
    file write `fh_pair' "\footnotesize" _n
    file write `fh_pair' "\renewcommand{\arraystretch}{1.05}" _n
    file write `fh_pair' "\setlength{\LTleft}{0pt}" _n
    file write `fh_pair' "\setlength{\LTright}{0pt}" _n
    file write `fh_pair' "\begin{longtable}{>{\raggedright\arraybackslash}p{7.2cm}>{\raggedright\arraybackslash}p{2.8cm}>{\raggedleft\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}p{3.0cm}}" _n
    file write `fh_pair' "\caption{Pairwise projected differences in physical inactivity across PM2.5 scenarios (2050)}\\\\" _n
    file write `fh_pair' "\toprule" _n
    file write `fh_pair' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair' "\midrule" _n
    file write `fh_pair' "\endfirsthead" _n
    file write `fh_pair' "\toprule" _n
    file write `fh_pair' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair' "\midrule" _n
    file write `fh_pair' "\endhead" _n
    file write `fh_pair' "\midrule" _n
    file write `fh_pair' "\multicolumn{4}{r}{\footnotesize Continued on next page} \\\\" _n
    file write `fh_pair' "\endfoot" _n
    file write `fh_pair' "\bottomrule" _n
    file write `fh_pair' "\endlastfoot" _n

    file write `fh_pair_annex' "\begin{landscape}" _n
    file write `fh_pair_annex' "\begin{center}" _n
    file write `fh_pair_annex' "\setlength{\tabcolsep}{3pt}" _n
    file write `fh_pair_annex' "\renewcommand{\arraystretch}{0.90}" _n
    file write `fh_pair_annex' "\scriptsize" _n
    file write `fh_pair_annex' "\setlength{\LTleft}{0pt plus 1fil}" _n
    file write `fh_pair_annex' "\setlength{\LTright}{0pt plus 1fil}" _n
    file write `fh_pair_annex' "\begin{longtable}{>{\raggedright\arraybackslash}p{6.8cm}>{\raggedright\arraybackslash}p{2.8cm}>{\raggedleft\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}p{2.8cm}}" _n
    file write `fh_pair_annex' "\caption{Pairwise projected differences in physical inactivity across PM\$_{2.5}\$ scenarios by 2050}" _n
    file write `fh_pair_annex' "\label{tab:pm25_projection_pairwise_annex}\\\\" _n
    file write `fh_pair_annex' "\toprule" _n
    file write `fh_pair_annex' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_annex' "\midrule" _n
    file write `fh_pair_annex' "\endfirsthead" _n
    file write `fh_pair_annex' "\toprule" _n
    file write `fh_pair_annex' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_annex' "\midrule" _n
    file write `fh_pair_annex' "\endhead" _n
    file write `fh_pair_annex' "\midrule" _n
    file write `fh_pair_annex' "\multicolumn{4}{r}{\scriptsize Continued on next page} \\\\" _n
    file write `fh_pair_annex' "\endfoot" _n
    file write `fh_pair_annex' "\bottomrule" _n
    file write `fh_pair_annex' "\endlastfoot" _n

    levelsof region_order, local(regions_pair)
    foreach r of local regions_pair {
        quietly levelsof region_name if region_order==`r', local(rname) clean
        local rname_clean = subinstr("`rname'", "&", "\&", .)
        local rname_clean = subinstr("`rname_clean'", "_", "\_", .)
        local region_cell "`rname_clean'"

        foreach ps in S26v45 S26v85 S45v85 {
            quietly summarize dPI_pp if region_order==`r' & pair_scenario=="`ps'", meanonly
            local b = r(mean)
            quietly summarize dPI_pp_ci_low if region_order==`r' & pair_scenario=="`ps'", meanonly
            local l = r(mean)
            quietly summarize dPI_pp_ci_high if region_order==`r' & pair_scenario=="`ps'", meanonly
            local u = r(mean)

            local sb : display %7.3f `b'
            local sl : display %7.3f `l'
            local su : display %7.3f `u'
            local sb = trim("`sb'")
            local sl = trim("`sl'")
            local su = trim("`su'")

            local plabel = "`ps'"
            if "`ps'" == "S26v45" local plabel "RCP2.6-RCP4.5"
            if "`ps'" == "S26v85" local plabel "RCP2.6-RCP8.5"
            if "`ps'" == "S45v85" local plabel "RCP4.5-RCP8.5"

            file write `fh_pair' "`region_cell' & `plabel' & `sb' & [`sl', `su'] \\\\" _n
            file write `fh_pair_annex' "`region_cell' & `plabel' & `sb' & [`sl', `su'] \\\\" _n
            local region_cell ""
        }
        file write `fh_pair' "\addlinespace[0.2em]" _n
        file write `fh_pair_annex' "\addlinespace[0.2em]" _n
    }

    file write `fh_pair' "\midrule" _n
    file write `fh_pair' "\multicolumn{4}{l}{\footnotesize Notes: Entries are pairwise differences in projected PI (percentage points), from absolute 2050 scenarios. 95\% CI from coefficient uncertainty only. Rows = `n_rows_pair'; regions = `n_regions_pair'.}" _n
    file write `fh_pair' "\end{longtable}" _n
    file write `fh_pair' "\end{landscape}" _n
    file write `fh_pair' "\end{document}" _n
    file close `fh_pair'
    file write `fh_pair_annex' "\end{longtable}" _n
    file write `fh_pair_annex' "\begin{minipage}{0.97\linewidth}" _n
    file write `fh_pair_annex' "\vspace{0.35em}" _n
    file write `fh_pair_annex' "\scriptsize\textit{Notes:} \(\Delta PI\) is reported in percentage points. Each row compares the implied 2050 physical inactivity projection under two PM\$_{2.5}\$ scenarios for the same FASST region. Confidence intervals propagate uncertainty from the benchmark IV coefficient only. Rows = `n_rows_pair'; regions = `n_regions_pair'." _n
    file write `fh_pair_annex' "\end{minipage}" _n
    file write `fh_pair_annex' "\end{center}" _n
    file write `fh_pair_annex' "\end{landscape}" _n
    file close `fh_pair_annex'
restore

preserve
    clear
    tempfile pairproj
    save "`pairproj'", emptyok replace

    local pair_files ///
        delta_PM25_RCP26_2050_vs_RCP45_2050.csv ///
        delta_PM25_RCP26_2050_vs_RCP85_2050.csv ///
        delta_PM25_RCP45_2050_vs_RCP85_2050.csv

    foreach f in `pair_files' {
        import delimited using "`projdir'/`f'", varnames(1) encoding("UTF-8") clear
        gen source_file = "`f'"

        capture confirm numeric variable delta_pm25_pop_exposed_ugm3
        if _rc destring delta_pm25_pop_exposed_ugm3, replace force

        append using "`pairproj'"
        save "`pairproj'", replace
    }

    use "`pairproj'", clear
    rename country region_code
    replace region_code = upper(strtrim(region_code))
    merge m:1 region_code using "`region_defs'", keep(master match) gen(_m_region_pair)

    gen pair_scenario = ""
    replace pair_scenario = "S26v45" if scenario == "RCP26_2050_vs_RCP45_2050"
    replace pair_scenario = "S26v85" if scenario == "RCP26_2050_vs_RCP85_2050"
    replace pair_scenario = "S45v85" if scenario == "RCP45_2050_vs_RCP85_2050"
    drop if pair_scenario == ""

    gen ref_scenario = ""
    replace ref_scenario = "RCP26" if inlist(pair_scenario, "S26v45", "S26v85")
    replace ref_scenario = "RCP45" if pair_scenario == "S45v85"

    gen scen_scenario = ""
    replace scen_scenario = "RCP45" if pair_scenario == "S26v45"
    replace scen_scenario = "RCP85" if pair_scenario == "S26v85"
    replace scen_scenario = "RCP85" if pair_scenario == "S45v85"

    merge m:1 region_code ref_scenario using "`abs_ref_for_pairs'", keep(master match) gen(_m_ref_pair)
    merge m:1 region_code scen_scenario using "`abs_scen_for_pairs'", keep(master match) gen(_m_scen_pair)

    gen matched_pair = (_m_region_pair == 3 & _m_ref_pair == 3 & _m_scen_pair == 3)

    rename delta_pm25_pop_exposed_ugm3 delta_pm25_pairwise_ugm3

    gen PM25_proj_pair = PM25_ref + delta_pm25_pairwise_ugm3 if matched_pair
    gen invalid_pm_pair = matched_pair & (PM25_ref <= 0 | PM25_proj_pair <= 0)

    gen d_lnpm25_10_pair = .
    replace d_lnpm25_10_pair = (ln(PM25_proj_pair) - ln(PM25_ref)) / ln(1.1) if matched_pair & invalid_pm_pair == 0

    gen dPI_pp = `beta_hat' * d_lnpm25_10_pair

    gen dPI_lo_tmp = b_lo * d_lnpm25_10_pair
    gen dPI_hi_tmp = b_hi * d_lnpm25_10_pair
    gen dPI_pp_ci_low  = cond(dPI_lo_tmp < dPI_hi_tmp, dPI_lo_tmp, dPI_hi_tmp)
    gen dPI_pp_ci_high = cond(dPI_lo_tmp < dPI_hi_tmp, dPI_hi_tmp, dPI_lo_tmp)
    drop dPI_lo_tmp dPI_hi_tmp

    gen dPI_pp_scen = dPI_pp_ref + dPI_pp
    gen PI_proj = PI_base + dPI_pp_scen

    gen pair_order = .
    replace pair_order = 1 if pair_scenario == "S26v85"
    replace pair_order = 2 if pair_scenario == "S26v45"
    replace pair_order = 3 if pair_scenario == "S45v85"
    gen pair_label = pair_scenario
    replace pair_label = "RCP8.5 - RCP2.6" if pair_scenario == "S26v85"
    replace pair_label = "RCP4.5 - RCP2.6" if pair_scenario == "S26v45"
    replace pair_label = "RCP8.5 - RCP4.5" if pair_scenario == "S45v85"

    gen dPI_pp_from_main = dPI_pp_scen_abs - dPI_pp_ref
    gen dPI_gap_vs_from_main = dPI_pp - dPI_pp_from_main
    gen PM25_gap_vs_from_main = PM25_proj_pair - PM25_scen_abs

    order region_order region_code region_name scenario source_file pair_scenario pair_label ///
        pair_order ref_scenario scen_scenario delta_pm25_pairwise_ugm3 ///
        PM25_base PI_base PM25_ref PM25_proj_pair PM25_scen_abs ///
        d_lnpm25_10_ref d_lnpm25_10_pair d_lnpm25_10_scen_abs ///
        dPI_pp_ref dPI_pp dPI_pp_ci_low dPI_pp_ci_high dPI_pp_scen ///
        dPI_pp_scen_abs dPI_gap_vs_from_main PI_proj_ref PI_proj ///
        PI_proj_scen_abs matched_pair invalid_pm_pair _m_region_pair ///
        _m_ref_pair _m_scen_pair
    sort region_order pair_order
    export delimited using "PI_change_PM25_pairwise_scenarios_long.csv", replace

    tempname fh_pair_direct fh_pair_annex_direct
    quietly count if matched_pair & invalid_pm_pair == 0
    local n_rows_pair_direct = r(N)
    bysort region_order: gen __tag_region_pair_direct = (_n == 1)
    quietly count if __tag_region_pair_direct & matched_pair & invalid_pm_pair == 0
    local n_regions_pair_direct = r(N)
    drop __tag_region_pair_direct

    file open `fh_pair_direct' using "Table_PM25_PI_projection_pairwise_frommain.tex", write replace
    file open `fh_pair_annex_direct' using "outputs\\tables\\manuscript\\Table_PM25_PI_projection_pairwise_annex.tex", write replace
    file write `fh_pair_direct' "\documentclass{article}" _n
    file write `fh_pair_direct' "\usepackage{booktabs}" _n
    file write `fh_pair_direct' "\usepackage{array}" _n
    file write `fh_pair_direct' "\usepackage{geometry}" _n
    file write `fh_pair_direct' "\usepackage{longtable}" _n
    file write `fh_pair_direct' "\usepackage{pdflscape}" _n
    file write `fh_pair_direct' "\geometry{margin=2.5cm}" _n
    file write `fh_pair_direct' "\begin{document}" _n
    file write `fh_pair_direct' "\begin{landscape}" _n
    file write `fh_pair_direct' "\footnotesize" _n
    file write `fh_pair_direct' "\renewcommand{\arraystretch}{1.05}" _n
    file write `fh_pair_direct' "\setlength{\LTleft}{0pt}" _n
    file write `fh_pair_direct' "\setlength{\LTright}{0pt}" _n
    file write `fh_pair_direct' "\begin{longtable}{>{\raggedright\arraybackslash}p{7.2cm}>{\raggedright\arraybackslash}p{2.8cm}>{\raggedleft\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}p{3.0cm}}" _n
    file write `fh_pair_direct' "\caption{Pairwise projected differences in physical inactivity across PM2.5 scenarios (2050)}\\\\" _n
    file write `fh_pair_direct' "\toprule" _n
    file write `fh_pair_direct' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_direct' "\midrule" _n
    file write `fh_pair_direct' "\endfirsthead" _n
    file write `fh_pair_direct' "\toprule" _n
    file write `fh_pair_direct' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_direct' "\midrule" _n
    file write `fh_pair_direct' "\endhead" _n
    file write `fh_pair_direct' "\midrule" _n
    file write `fh_pair_direct' "\multicolumn{4}{r}{\footnotesize Continued on next page} \\\\" _n
    file write `fh_pair_direct' "\endfoot" _n
    file write `fh_pair_direct' "\bottomrule" _n
    file write `fh_pair_direct' "\endlastfoot" _n

    file write `fh_pair_annex_direct' "\begin{landscape}" _n
    file write `fh_pair_annex_direct' "\begin{center}" _n
    file write `fh_pair_annex_direct' "\setlength{\tabcolsep}{3pt}" _n
    file write `fh_pair_annex_direct' "\renewcommand{\arraystretch}{0.90}" _n
    file write `fh_pair_annex_direct' "\scriptsize" _n
    file write `fh_pair_annex_direct' "\setlength{\LTleft}{0pt plus 1fil}" _n
    file write `fh_pair_annex_direct' "\setlength{\LTright}{0pt plus 1fil}" _n
    file write `fh_pair_annex_direct' "\begin{longtable}{>{\raggedright\arraybackslash}p{6.8cm}>{\raggedright\arraybackslash}p{2.8cm}>{\raggedleft\arraybackslash}p{1.9cm}>{\raggedleft\arraybackslash}p{2.8cm}}" _n
    file write `fh_pair_annex_direct' "\caption{Pairwise projected differences in physical inactivity across PM\$_{2.5}\$ scenarios by 2050}" _n
    file write `fh_pair_annex_direct' "\label{tab:pm25_projection_pairwise_annex}\\\\" _n
    file write `fh_pair_annex_direct' "\toprule" _n
    file write `fh_pair_annex_direct' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_annex_direct' "\midrule" _n
    file write `fh_pair_annex_direct' "\endfirsthead" _n
    file write `fh_pair_annex_direct' "\toprule" _n
    file write `fh_pair_annex_direct' "Region & Comparison & \(\Delta PI\) (pp) & 95\% CI \\\\" _n
    file write `fh_pair_annex_direct' "\midrule" _n
    file write `fh_pair_annex_direct' "\endhead" _n
    file write `fh_pair_annex_direct' "\midrule" _n
    file write `fh_pair_annex_direct' "\multicolumn{4}{r}{\scriptsize Continued on next page} \\\\" _n
    file write `fh_pair_annex_direct' "\endfoot" _n
    file write `fh_pair_annex_direct' "\bottomrule" _n
    file write `fh_pair_annex_direct' "\endlastfoot" _n

    levelsof region_order if matched_pair & invalid_pm_pair == 0, local(regions_pair_direct)
    foreach r of local regions_pair_direct {
        quietly levelsof region_name if region_order==`r', local(rname) clean
        local rname_clean = subinstr("`rname'", "&", "\&", .)
        local rname_clean = subinstr("`rname_clean'", "_", "\_", .)
        local region_cell "`rname_clean'"

        foreach ps in S26v85 S26v45 S45v85 {
            quietly summarize dPI_pp if region_order==`r' & pair_scenario=="`ps'" & matched_pair & invalid_pm_pair == 0, meanonly
            local b = r(mean)
            quietly summarize dPI_pp_ci_low if region_order==`r' & pair_scenario=="`ps'" & matched_pair & invalid_pm_pair == 0, meanonly
            local l = r(mean)
            quietly summarize dPI_pp_ci_high if region_order==`r' & pair_scenario=="`ps'" & matched_pair & invalid_pm_pair == 0, meanonly
            local u = r(mean)

            local sb : display %7.3f `b'
            local sl : display %7.3f `l'
            local su : display %7.3f `u'
            local sb = trim("`sb'")
            local sl = trim("`sl'")
            local su = trim("`su'")

            local plabel = "`ps'"
            if "`ps'" == "S26v85" local plabel "RCP8.5-RCP2.6"
            if "`ps'" == "S26v45" local plabel "RCP4.5-RCP2.6"
            if "`ps'" == "S45v85" local plabel "RCP8.5-RCP4.5"

            file write `fh_pair_direct' "`region_cell' & `plabel' & `sb' & [`sl', `su'] \\\\" _n
            file write `fh_pair_annex_direct' "`region_cell' & `plabel' & `sb' & [`sl', `su'] \\\\" _n
            local region_cell ""
        }
        file write `fh_pair_direct' "\addlinespace[0.2em]" _n
        file write `fh_pair_annex_direct' "\addlinespace[0.2em]" _n
    }

    file write `fh_pair_direct' "\midrule" _n
    file write `fh_pair_direct' "\multicolumn{4}{l}{\footnotesize Notes: Entries are pairwise differences in projected PI (percentage points), computed from the direct pairwise PM2.5 contrast files and anchored on the first scenario in each comparison. 95\% CI from coefficient uncertainty only. Rows = `n_rows_pair_direct'; regions = `n_regions_pair_direct'.}" _n
    file write `fh_pair_direct' "\end{longtable}" _n
    file write `fh_pair_direct' "\end{landscape}" _n
    file write `fh_pair_direct' "\end{document}" _n
    file close `fh_pair_direct'
    file write `fh_pair_annex_direct' "\end{longtable}" _n
    file write `fh_pair_annex_direct' "\begin{minipage}{0.97\linewidth}" _n
    file write `fh_pair_annex_direct' "\vspace{0.35em}" _n
    file write `fh_pair_annex_direct' "\scriptsize\textit{Notes:} \(\Delta PI\) is reported in percentage points. Each row compares the implied 2050 physical inactivity projection under two PM\$_{2.5}\$ scenarios for the same FASST region, using the direct pairwise PM\$_{2.5}\$ contrast file for that comparison and anchoring the log change on the first listed scenario. Confidence intervals propagate uncertainty from the benchmark IV coefficient only. Rows = `n_rows_pair_direct'; regions = `n_regions_pair_direct'." _n
    file write `fh_pair_annex_direct' "\end{minipage}" _n
    file write `fh_pair_annex_direct' "\end{center}" _n
    file write `fh_pair_annex_direct' "\end{landscape}" _n
    file close `fh_pair_annex_direct'
restore

*-----------------------------------------------------------*
* 5ter. Global unweighted PI change table (SSP x PI0/PI1/PI2)
*-----------------------------------------------------------*
preserve
    keep if matched_base & invalid_pm_proj == 0
    keep scenario d_lnpm25_10
    keep if inlist(scenario, "RCP26", "RCP45", "RCP85")
    collapse (mean) mean_dlog = d_lnpm25_10, by(scenario)

    gen ssp = ""
    replace ssp = "ssp126" if scenario == "RCP26"
    replace ssp = "ssp245" if scenario == "RCP45"
    replace ssp = "ssp585" if scenario == "RCP85"
    keep if ssp != ""

    expand 3
    bysort scenario: gen __k = _n
    gen outcome = ""
    replace outcome = "PI0" if __k == 1
    replace outcome = "PI1" if __k == 2
    replace outcome = "PI2" if __k == 3
    drop __k

    gen beta = .
    gen se = .
    replace beta = `beta_hat' if outcome == "PI0"
    replace se   = `beta_se'  if outcome == "PI0"
    replace beta = `beta_hat_PI1' if outcome == "PI1"
    replace se   = `beta_se_PI1'  if outcome == "PI1"
    replace beta = `beta_hat_PI2' if outcome == "PI2"
    replace se   = `beta_se_PI2'  if outcome == "PI2"

    gen est = beta * mean_dlog
    gen b_lo = beta - 1.96 * se
    gen b_hi = beta + 1.96 * se
    gen ci_lo_tmp = b_lo * mean_dlog
    gen ci_hi_tmp = b_hi * mean_dlog
    gen ci_low = cond(ci_lo_tmp < ci_hi_tmp, ci_lo_tmp, ci_hi_tmp)
    gen ci_high = cond(ci_lo_tmp < ci_hi_tmp, ci_hi_tmp, ci_lo_tmp)
    drop b_lo b_hi ci_lo_tmp ci_hi_tmp

    gen t_abs = abs(beta / se)
    gen stars = cond(t_abs >= 2.576, "***", cond(t_abs >= 1.96, "**", cond(t_abs >= 1.645, "*", "")))
    drop t_abs

    gen est_str = string(est, "%9.2f") + stars
    replace est_str = trim(est_str)
    gen lo_str = trim(string(ci_low, "%9.2f"))
    gen hi_str = trim(string(ci_high, "%9.2f"))
    gen ci_str = "[" + lo_str + ", " + hi_str + "]"
    drop lo_str hi_str

    order scenario ssp outcome mean_dlog beta se est ci_low ci_high stars est_str ci_str
    sort ssp outcome
    export delimited using "`outdir_derived'/PI_change_PM25_global_unweighted_linear_combinations.csv", replace

    foreach s in ssp126 ssp245 ssp585 {
        foreach o in PI0 PI1 PI2 {
            quietly levelsof est_str if ssp=="`s'" & outcome=="`o'", local(tmp_est) clean
            quietly levelsof ci_str if ssp=="`s'" & outcome=="`o'", local(tmp_ci) clean
            local E_`s'_`o' "`tmp_est'"
            local C_`s'_`o' "`tmp_ci'"
        }
    }

    tempname fh_global
    file open `fh_global' using "`outdir_tables'/Table_PM25_global_PI_change.tex", write replace
    file write `fh_global' "\begin{table}[htbp]\centering" _n
    file write `fh_global' "\caption{Global physical inactivity change (\%) attributable to PM\$_{2.5}\$ scenarios by 2050}" _n
    file write `fh_global' "\label{tab:linear_combinations_pm25}" _n
    file write `fh_global' "\setlength{\tabcolsep}{3pt}" _n
    file write `fh_global' "\renewcommand{\arraystretch}{0.90}" _n
    file write `fh_global' "\scriptsize" _n
    file write `fh_global' "\begin{tabular}{llll}" _n
    file write `fh_global' "\toprule" _n
    file write `fh_global' "Scenario & PI0 & PI1 & PI2 \\\\" _n
    file write `fh_global' "\midrule" _n
    file write `fh_global' "RCP2.6 & `E_ssp126_PI0' & `E_ssp126_PI1' & `E_ssp126_PI2' \\\\" _n
    file write `fh_global' " & `C_ssp126_PI0' & `C_ssp126_PI1' & `C_ssp126_PI2' \\\\" _n
    file write `fh_global' "RCP4.5 & `E_ssp245_PI0' & `E_ssp245_PI1' & `E_ssp245_PI2' \\\\" _n
    file write `fh_global' " & `C_ssp245_PI0' & `C_ssp245_PI1' & `C_ssp245_PI2' \\\\" _n
    file write `fh_global' "RCP8.5 & `E_ssp585_PI0' & `E_ssp585_PI1' & `E_ssp585_PI2' \\\\" _n
    file write `fh_global' " & `C_ssp585_PI0' & `C_ssp585_PI1' & `C_ssp585_PI2' \\\\" _n
    file write `fh_global' "\bottomrule" _n
    file write `fh_global' "\end{tabular}" _n
    file write `fh_global' "\begin{minipage}{0.97\linewidth}" _n
    file write `fh_global' "\vspace{0.35em}" _n
    file write `fh_global' "\scriptsize\textit{Notes:} Each entry reports the projected percentage-point change in physical inactivity prevalence obtained by applying the benchmark Model~5 IV coefficient to the scenario-specific PM\$_{2.5}\$ delta. PI0 = both sexes; PI1 = men; PI2 = women. Brackets contain 95\% confidence intervals propagating coefficient uncertainty only. Significance: *** \$p<0.01\$." _n
    file write `fh_global' "\end{minipage}" _n
    file write `fh_global' "\end{table}" _n
    file close `fh_global'
restore

*-----------------------------------------------------------*
* 6. Quick checks                                            *
*-----------------------------------------------------------*
count
di as text "Rows in long output: " r(N)

count if matched_base == 0
di as text "Unmatched projection codes: " r(N)

count if _m_region != 3
di as text "Projection rows without region definition: " r(N)

count if _m_region == 3 & matched_base == 0
di as text "Defined regions without valid weighted baseline: " r(N)

count if invalid_pm_proj == 1
di as text "Rows with non-positive PM for log transform: " r(N)

preserve
    keep if matched_base & invalid_pm_proj == 0 & inlist(scenario, "RCP26", "RCP45", "RCP85")
    bysort region_code: gen tag_region = (_n == 1)
    count if tag_region == 1
    di as text "Regions in final main-scenario sample: " r(N)
restore

************************************************************
* End
************************************************************

