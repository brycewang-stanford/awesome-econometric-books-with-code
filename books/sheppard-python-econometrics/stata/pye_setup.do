* Common set-up of the reference runs (Sheppard's notes): the parity helpers,
* the data cache (python pye_data.py downloads the data and writes CSV copies
* there, including the random draws of Chapters 19 and 22) and
*   Mata q7(x, p)   the quantile pandas' describe() reports (linear
*                   interpolation, R type 7)
*   pye_use name    import <cache>/csv/<name>.csv as doubles, names as in the file
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env SHEPPARD_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/sheppard-data"
global csv "`cache'/csv"

capture program drop pye_use
program define pye_use
    args name
    import delimited using "$csv/`name'.csv", clear asdouble varnames(1) case(preserve)
end

capture mata: mata drop q7()
mata:
real scalar q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(select(x, x :< .), 1)
    h = (rows(s) - 1) * p + 1
    lo = floor(h)
    if (lo >= rows(s)) return(s[rows(s)])
    return(s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
end
