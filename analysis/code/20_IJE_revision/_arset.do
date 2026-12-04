*==============================================================================*
* Anderson-Rubin 95% confidence set for one endogenous regressor and one
* instrument, cluster-robust by country (closed form, test inversion).
* Inputs: FWL residuals (fixed effects and covariates partialled out) of the
* outcome y, the endogenous exposure d and the instrument z, the cluster id,
* and the cluster-robust standard error of the reduced-form coefficient as
* reported by reghdfe on the same sample and regressors. The raw score
* covariance of (rf, fs) is rescaled so that its rf element equals that
* squared standard error, which applies reghdfe's finite-sample correction,
* G/(G-1)*(N-1)/(N-K), to the whole matrix.
*   rf = z'y/z'z, fs = z'd/z'z
*   set = {b : (rf - b*fs)^2 <= chi2(1, 0.95) * (Vrr - 2b*Vrf + b^2*Vff)}
* Used by 02_iv_additional_specs.do, 03_survey_sensitivity.do,
* 06_targeted_checks.do and 10_survey_coverage_samples.do.
*==============================================================================*
capture mata: mata drop arset()
mata:
string scalar arset(string scalar yv, string scalar dv, string scalar zv, string scalar idv, real scalar rfse)
{
    real colvector y, d, z, id, u, v, Su, Sv
    real matrix info, V
    real scalar zz, rf, fs, G, g, c, A, B, C, disc, r1, r2
    y = st_data(., yv); d = st_data(., dv); z = st_data(., zv); id = st_data(., idv)
    zz = z'z; rf = (z'y)/zz; fs = (z'd)/zz
    u = y - z*rf; v = d - z*fs
    info = panelsetup(id, 1); G = rows(info)
    Su = J(G,1,.); Sv = J(G,1,.)
    for (g=1; g<=G; g++) {
        Su[g] = sum((z:*u)[|info[g,1] \ info[g,2]|])
        Sv[g] = sum((z:*v)[|info[g,1] \ info[g,2]|])
    }
    V = ((Su,Sv)'(Su,Sv)) / zz^2
    V = V * (rfse^2 / V[1,1])
    c = invchi2(1, 0.95)
    A = fs^2 - c*V[2,2]; B = -2*(rf*fs - c*V[1,2]); C = rf^2 - c*V[1,1]
    disc = B^2 - 4*A*C
    if (A > 0) {
        if (disc < 0) return("empty")
        r1 = (-B - sqrt(disc))/(2*A); r2 = (-B + sqrt(disc))/(2*A)
        return(sprintf("[%5.2f, %5.2f]", r1, r2))
    }
    if (disc < 0) return("(-inf, +inf)")
    r1 = (-B - sqrt(disc))/(2*A); r2 = (-B + sqrt(disc))/(2*A)
    return(sprintf("(-inf, %5.2f] U [%5.2f, +inf)", min((r1,r2)), max((r1,r2))))
}
end
