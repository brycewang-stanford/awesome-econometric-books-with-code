* Common set-up of the reference runs: the parity helpers and the data cache
* (python nts_data.py downloads the book's data and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env NTS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/nts-data"
global csv "`cache'/csv"
* Newton-Raphson with tight tolerances: Stata's arima and arch stop their
* default iterations short of the maximum of the likelihood.
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
capture program drop ldcsv
program define ldcsv
    * ldcsv <name>: load a CSV copy and set t = 1, 2, ... as the time variable
    import delimited using "$csv/`1'.csv", clear asdouble
    gen t = _n
    tsset t
end
