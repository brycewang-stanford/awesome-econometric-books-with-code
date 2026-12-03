* Common set-up of the reference runs: the parity helpers and the data cache
* (python rp_data.py writes the PoEdata datasets into it as .dta files).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env RPOE4_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/rpoe4-data"
global rp "`cache'"
set type double
