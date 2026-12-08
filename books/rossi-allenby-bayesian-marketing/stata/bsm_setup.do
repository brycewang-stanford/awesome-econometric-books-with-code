* Common set-up of the reference runs: the parity helpers and the data cache.
* python bsm_data.py downloads bayesm's data and writes CSV copies into
* <cache>/csv; the chapter scripts write their simulated data there too
* (python chNN_*.py before a do-file that reads simulated data).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BSM_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bsm-data"
global csv "`cache'/csv"
mata:
// R's default quantile (type 7) of a column vector
real scalar q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar n, h, lo
    s = sort(select(x, x :< .), 1)
    n = rows(s)
    h = (n - 1) * p + 1
    lo = floor(h)
    if (lo >= n) return(s[n])
    return(s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
end
