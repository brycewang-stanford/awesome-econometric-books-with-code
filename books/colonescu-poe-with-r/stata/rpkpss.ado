*! rpkpss.ado -- KPSS level-stationarity statistic (urca::ur.kpss, type "mu")
* rpkpss <var> [if], lags(#): r(stat); lags default trunc(3*sqrt(n)/13), as forecast::ndiffs
program define rpkpss, rclass
    syntax varname [if] [, lags(integer -1)]
    marksample touse
    mata: _rpkpss("`varlist'", "`touse'", `lags')
    return scalar stat = r_stat
    return scalar lags = r_lags
    scalar drop r_stat r_lags
end

mata:
void _rpkpss(string scalar v, string scalar tv, real scalar l)
{
    real colvector y, e, S
    real scalar n, s2, j
    y = st_data(., v, tv)
    n = rows(y)
    if (l < 0) l = trunc(3 * sqrt(n) / 13)
    e = y :- mean(y)
    S = runningsum(e)
    s2 = e'e / n
    for (j = 1; j <= l; j++) s2 = s2 + 2 / n * (1 - j / (l + 1)) * (e[|j + 1 \ n|]' * e[|1 \ n - j|])
    st_numscalar("r_stat", (S'S / n^2) / s2)
    st_numscalar("r_lags", l)
}
end
