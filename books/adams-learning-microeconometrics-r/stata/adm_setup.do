* Common set-up of the reference runs: the parity helpers and the data cache
* (python adm_data.py downloads the data into it; the chapter scripts write
* their simulated draws to $adm/sim, so run a chapter script before its
* do-file).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ADAMS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/adams-data"
global adm "`cache'"
* R's quantile(type = 7) of a column vector
capture mata: mata drop rq7()
mata:
real scalar rq7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1)*p + 1
    lo = floor(h)
    if (lo >= rows(s)) return(s[rows(s)])
    return(s[lo] + (h - lo)*(s[lo + 1] - s[lo]))
}
end
