* Common set-up of the reference runs: the parity helpers and the data cache
* (python frf_data.py downloads the book's data and writes CSV copies of the
* prices and the Chapter 7 draws there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env FRF_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/frf-data"
global csv "`cache'/csv"
global sim "`cache'/sim"
* Newton-Raphson with tight tolerances (Stata's arch stops its default
* iterations short of the maximum); technique(nr) gives OIM standard errors.
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
