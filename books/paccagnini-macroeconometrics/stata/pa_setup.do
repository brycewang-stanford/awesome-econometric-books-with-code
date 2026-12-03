* Common set-up of the reference runs: the parity helpers and the data cache
* (python pa_data.py downloads the author's data and writes the CSV copies).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env PACCAGNINI_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/paccagnini-data"
global pa "`cache'"
global sim "`cache'/sim"
* Newton-Raphson with tight tolerances, so that Stata stops at the maximum
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000)
