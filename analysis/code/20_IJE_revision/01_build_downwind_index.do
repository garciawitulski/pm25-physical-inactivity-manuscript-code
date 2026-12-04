*==============================================================================*
* Upwind and downwind (180-degree rotated) imported-pollution indices.
* Rebuilds the main imported-pollution index from the same monthly emissions,
* source-receptor distances, bearings and monthly wind directions, and builds
* the downwind version by rotating the receptor wind direction by 180 degrees:
*   upwind   w_wind = max(cos(dtheta), 0)        (main instrument)
*   downwind w_wind = max(cos(dtheta + 180), 0)  = max(-cos(dtheta), 0)
* Distance weight w = 1/(1+(d/300)^2), no maximum distance; wind speed unused.
* Pair distance and bearing: taken from the original pair file
* (outputs/diagnostic_wind_weights_2010_07.csv, pairs within 8000 km) and,
* for the remaining pairs, computed from the country lat/lon stored in
* WB_countries_Admin0_10m.dta (haversine distance, initial bearing).
* Output: outputs/ije_revision/index_upwind_downwind_country_year.dta
*         (read by 02_iv_additional_specs.do and 09_trend_absorption.do) and
*         outputs/ije_revision/pairs_distance_bearing.dta
*         (read by 06_targeted_checks.do)
* Run from the project root (analysis/).
*==============================================================================*
version 15.0
clear all
set more off

* --- country coordinates
use "WB_countries_Admin0_10m/WB_countries_Admin0_10m.dta", clear
gen str3 iso3 = ISO_A3
replace iso3 = ISO_A3_EH if iso3 == "-99"
replace iso3 = WB_A3     if iso3 == "-99"
drop if iso3 == "-99" | iso3 == "" | missing(lat, lon)
duplicates drop iso3, force
keep iso3 lat lon
tempfile cents
save `cents'

* --- all ordered pairs with computed distance and bearing
rename (iso3 lat lon) (iso_i lat_i lon_i)
cross using `cents'
rename (iso3 lat lon) (iso_j lat_j lon_j)
drop if iso_i == iso_j
local r = _pi/180
gen double dlat = (lat_j - lat_i)*`r'
gen double dlon = (lon_j - lon_i)*`r'
gen double a = sin(dlat/2)^2 + cos(lat_i*`r')*cos(lat_j*`r')*sin(dlon/2)^2
gen double dist_c = 2*6378.137*asin(min(1, sqrt(a)))
gen double az_c = mod(atan2(sin(dlon)*cos(lat_j*`r'), ///
    cos(lat_i*`r')*sin(lat_j*`r') - sin(lat_i*`r')*cos(lat_j*`r')*cos(dlon)) / `r' + 360, 360)
keep iso_i iso_j dist_c az_c
tempfile pairs_c
save `pairs_c'

* --- original pair attributes where available
import delimited using "outputs/diagnostic_wind_weights_2010_07.csv", varnames(1) clear
keep iso_i iso_j dist_km az
duplicates drop iso_i iso_j, force
merge 1:1 iso_i iso_j using `pairs_c'
di "pairs from original file only: "
count if _merge == 1
count if _merge == 3
* agreement between original and computed attributes on the common pairs
gen double d_ratio = dist_c/dist_km if _merge == 3
gen double az_diff = abs(mod(az_c - az + 180, 360) - 180) if _merge == 3
summarize d_ratio az_diff, detail
gen byte src_orig = !missing(dist_km)
replace dist_km = dist_c if missing(dist_km)
replace az      = az_c   if missing(az)
gen double w = 1/(1 + (dist_km/300)^2)
keep iso_i iso_j dist_km az w src_orig
tempfile pairs
save `pairs'
save "outputs/ije_revision/pairs_distance_bearing.dta", replace

* --- monthly emissions: sum of the six species by source-year-month
import delimited using "outputs/emis_country_year_month_species.csv", varnames(1) clear
keep if inlist(substance, "SO2", "NOX", "NH3", "NMVOC", "OC", "BC")
collapse (sum) value_m, by(iso3 year month)
rename iso3 iso_j
tempfile emis
save `emis'

* --- monthly receptor wind direction
import delimited using "outputs/wind_country_year_month.csv", varnames(1) clear
rename iso3 iso_i
keep iso_i year month dir_from
drop if missing(dir_from)
duplicates drop iso_i year month, force
tempfile wind
save `wind'

* --- build by year
tempfile acc
local first 1
forvalues y = 2000/2020 {
    use `wind' if year == `y', clear
    joinby iso_i using `pairs'
    merge m:1 iso_j year month using `emis', keep(match) nogen
    gen double dth  = (dir_from - az) * _pi / 180
    gen double up   = w * max(cos(dth), 0)  * value_m
    gen double down = w * max(-cos(dth), 0) * value_m
    collapse (sum) z_up = up z_down = down, by(iso_i year)
    if `first' {
        save `acc'
        local first 0
    }
    else {
        append using `acc'
        save `acc', replace
    }
}
use `acc', clear
rename iso_i iso3
gen double lnz_up   = ln(z_up)
gen double lnz_down = ln(z_down)
label var lnz_up   "ln imported-pollution index, upwind (rebuilt)"
label var lnz_down "ln imported-pollution index, downwind (wind rotated 180 degrees)"

* --- check against the published instrument
preserve
import delimited using "outputs/shift_upwind_country_year_from_monthly.csv", varnames(1) clear
gen double z_orig = shift_q1 + shift_q2 + shift_q3 + shift_q4
keep iso3 year z_orig
tempfile orig
save `orig'
restore
merge 1:1 iso3 year using `orig', keep(master match) nogen
gen double ratio_up_orig = z_up / z_orig
summarize ratio_up_orig, detail
gen double lnz_orig = ln(z_orig)
corr lnz_up lnz_orig lnz_down
compress
save "outputs/ije_revision/index_upwind_downwind_country_year.dta", replace
