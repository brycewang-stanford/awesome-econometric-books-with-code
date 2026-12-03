* Common set-up of the reference runs: the parity helpers and the data cache
* (python mx_data.py writes the book's datasets into it as .dta files).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env MICSR_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/micsr-data"
global mx "`cache'"
set type double
