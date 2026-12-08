*! pdiag.ado -- DeclareDesign's default diagnosands over the simulated data sets in memory
* pdiag <id>, cmd(<command>) term(<column of r(table)>) inq(<inquiry var>)
*        [opts(<options>) cond(<& extra condition>) df(<expression>) post(<command>)]
* For each sim s: `cmd' if sim==s `cond', `opts'; then `post' (e.g. margins);
* estimate, s.e., p and 95% CI are read from r(table) (or from t(df) when df()
* is given). Exports bias, rmse, power, coverage, mean_se, mean_est
* A zero s.e. gets p = 0 and CI = [b, b], as estimatr reports it.
* (with noexport only leaves them in the scalars pd_bias pd_rmse pd_power pd_cov pd_mse pd_mest).
program define pdiag
    syntax name(name=id), cmd(string asis) term(string) inq(varname) ///
        [opts(string asis) cond(string asis) df(string) post(string asis) NOEXPort]
    quietly summarize sim, meanonly
    local S = r(max)
    tempname R T
    matrix `R' = J(`S', 6, .)
    forvalues s = 1/`S' {
        if `"`opts'"' != "" capture quietly `cmd' if sim == `s' `cond', `opts'
        else capture quietly `cmd' if sim == `s' `cond'
        if _rc continue
        if `"`post'"' != "" {
            capture quietly `post'
            if _rc continue
        }
        matrix `T' = r(table)
        local j = colnumb(`T', "`term'")
        local b = `T'[1, `j']
        local se = `T'[2, `j']
        if "`df'" != "" {
            local dfv = `df'
            local p = 2 * ttail(`dfv', abs(`b' / `se'))
            local ll = `b' - invttail(`dfv', .025) * `se'
            local ul = `b' + invttail(`dfv', .025) * `se'
        }
        else {
            local p = `T'[4, `j']
            local ll = `T'[5, `j']
            local ul = `T'[6, `j']
        }
        * r(table) shows a zero variance as a missing s.e.; _se[] has the 0
        if missing(`se') {
            capture local se = _se[`term']
            if _rc local se = .
        }
        if `se' == 0 & !missing(`b') {
            * no variation: estimatr reports s.e. 0, p 0 and a zero-width CI (Stata leaves them missing)
            local p = 0
            local ll = `b'
            local ul = `b'
        }
        quietly summarize `inq' if sim == `s', meanonly
        matrix `R'[`s', 1] = (`b', `se', `p', `ll', `ul', r(mean))
    }
    mata: _pdiag_stats("`R'")
    if "`noexport'" == "" pnum `id' bias pd_bias rmse pd_rmse power pd_power coverage pd_cov mean_se pd_mse mean_est pd_mest
end

mata:
void _pdiag_stats(string scalar name)
{
    real matrix R
    real colvector ok, e
    R = st_matrix(name)
    ok = rowmissing(R) :== 0
    R = select(R, ok)
    e = R[., 1] - R[., 6]
    st_numscalar("pd_bias", mean(e))
    st_numscalar("pd_rmse", sqrt(mean(e:^2)))
    st_numscalar("pd_power", mean(R[., 3] :<= .05))
    st_numscalar("pd_cov", mean((R[., 4] :<= R[., 6]) :& (R[., 6] :<= R[., 5])))
    st_numscalar("pd_mse", mean(R[., 2]))
    st_numscalar("pd_mest", mean(R[., 1]))
}
end
