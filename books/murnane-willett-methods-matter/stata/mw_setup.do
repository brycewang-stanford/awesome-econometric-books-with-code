* Common set-up of the reference runs: the parity helpers and the data cache
* (python mwm_data.py downloads the book's data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env MWM_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/mwm-data"
global dd "`cache'"
