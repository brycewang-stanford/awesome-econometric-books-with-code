*! pst.ado -- after streg: coefficients (pex), the ancillary parameter and the information criteria
* pst <id>: terms of the first equation; <id>_aux: ll, k, aic, bic and the ancillary parameter
program define pst
    args id
    pex `id'
    local anc ""
    if "`e(cmd)'" == "weibull" local anc "ln_p"
    if "`e(cmd)'" == "lnormal" local anc "lnsigma"
    if "`e(cmd)'" == "llogistic" local anc "lngamma"
    if "`e(cmd)'" == "gompertz" local anc "gamma"
    local k = e(k)
    if "`anc'" != "" {
        pnum `id'_aux ll e(ll) aic -2*e(ll)+2*`k' bic -2*e(ll)+ln(e(N))*`k' anc _b[/`anc'] anc_se _se[/`anc']
    }
    else {
        pnum `id'_aux ll e(ll) aic -2*e(ll)+2*`k' bic -2*e(ll)+ln(e(N))*`k'
    }
end
