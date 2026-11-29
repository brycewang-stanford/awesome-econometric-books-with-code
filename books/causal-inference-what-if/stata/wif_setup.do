* Common set-up of the reference runs: the parity helpers and the data cache
* (python whatif_data.py downloads nhefs.dta and draws the bootstrap ids).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env WHATIF_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/whatif-data"
global wif "`cache'"
