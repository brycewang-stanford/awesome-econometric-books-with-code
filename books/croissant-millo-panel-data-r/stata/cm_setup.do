* Common set-up of the reference runs: the parity helpers and the data cache
* (python cm_data.py writes the pder datasets into it as .dta files).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env PDER_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/pder-data"
global cm "`cache'"
set type double
