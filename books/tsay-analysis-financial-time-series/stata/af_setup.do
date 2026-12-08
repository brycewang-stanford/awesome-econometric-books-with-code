* Common set-up of the reference runs: the parity helpers and the data cache
* (python af_data.py downloads the book's data and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env AFTS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/afts-data"
global csv "`cache'/csv"
global sim "`cache'/sim"
* Newton-Raphson with tight tolerances: Stata's arima and arch stop their
* default iterations short of the maximum of the likelihood. (A tighter
* nrtolerance cannot be met in floating point: the fits then back up to the
* iteration limit.)
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
