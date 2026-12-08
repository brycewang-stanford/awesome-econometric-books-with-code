* Common set-up of the reference runs: the parity helpers and the CSV copies
* of the book's data (python mts_data.py downloads the data and writes them).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env MTS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/mts-data"
global csv "`cache'/csv"
* Newton-Raphson with tight tolerances: Stata's arch stops its default
* iterations short of the maximum of the likelihood.
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
