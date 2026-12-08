* Common set-up of the reference runs: the parity helpers and the data cache
* (python vb_data.py downloads the book's data and copies the Stata files there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env VERBEEK_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/verbeek-data"
global dta "`cache'/dta"
* Newton-Raphson with tight tolerances for arima and arch (Stata's default
* stopping rule ends short of the maximum of the likelihood).
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(200) vce(oim)
