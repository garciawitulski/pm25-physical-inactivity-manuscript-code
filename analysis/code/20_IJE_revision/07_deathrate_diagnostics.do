*==============================================================================*
* Role of crude death rate as a covariate of the main analysis.
* Within-country associations, in the main estimation sample, of the
* instrument with crude death rate and median age (country and year fixed
* effects, the other covariates of the main analysis, SE clustered by
* country), the IV regression of crude death rate on PM2.5, and the
* within-country correlation between crude death rate and median age.
* Output: outputs/ije_revision/deathrate_diagnostics.csv
* Reported in: Supplementary Methods S5 (text).
* Run from the project root (analysis/). Requires ivreg2, ranktest, reghdfe.
*==============================================================================*
version 15.0
clear all
set more off
set matsize 2000
local climate "tmean_weighted precipitation_weighted cld_weighted frs_weighted vap_weighted wet_weighted"

use "final_country_año_panel.dta", clear
capture confirm variable lnpm25_10
if _rc gen lnpm25_10 = lnpm25/ln(1.1)
quietly ivreg2 PI0 (lnpm25_10 = lnz_wind) `climate' lnGDPpc deathr pop_urb i.objectid i.año if _m_shift==3, ///
    partial(i.objectid i.año) cluster(objectid)
keep if e(sample)

tempfile res
tempname pf
postfile `pf' str70 quantity double(b se ll ul N nclust) using `res', replace

quietly reghdfe deathr lnz_wind `climate' lnGDPpc pop_urb, absorb(objectid año) vce(cluster objectid)
post `pf' ("Instrument -> crude death rate (per 1000)") (_b[lnz_wind]) (_se[lnz_wind]) ///
    (_b[lnz_wind]-1.96*_se[lnz_wind]) (_b[lnz_wind]+1.96*_se[lnz_wind]) (e(N)) (e(N_clust))

quietly ivreg2 deathr (lnpm25_10 = lnz_wind) `climate' lnGDPpc pop_urb i.objectid i.año, ///
    partial(i.objectid i.año) cluster(objectid)
post `pf' ("IV: 10% higher PM2.5 -> crude death rate (per 1000)") (_b[lnpm25_10]) (_se[lnpm25_10]) ///
    (_b[lnpm25_10]-1.96*_se[lnpm25_10]) (_b[lnpm25_10]+1.96*_se[lnpm25_10]) (e(N)) (e(N_clust))

quietly reghdfe medianage lnz_wind `climate' lnGDPpc pop_urb, absorb(objectid año) vce(cluster objectid)
post `pf' ("Instrument -> median age (years)") (_b[lnz_wind]) (_se[lnz_wind]) ///
    (_b[lnz_wind]-1.96*_se[lnz_wind]) (_b[lnz_wind]+1.96*_se[lnz_wind]) (e(N)) (e(N_clust))

quietly reghdfe deathr, absorb(objectid año) resid(rdr)
quietly reghdfe medianage, absorb(objectid año) resid(rma)
quietly corr rdr rma
local r = r(rho)
local n = r(N)
post `pf' ("Within-country correlation, crude death rate and median age") (`r') (.) (.) (.) (`n') (.)
postclose `pf'

use `res', clear
export delimited using "outputs/ije_revision/deathrate_diagnostics.csv", replace
list, clean noobs
