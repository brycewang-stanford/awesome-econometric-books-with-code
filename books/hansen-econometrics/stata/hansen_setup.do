* Common set-up of the reference runs: the parity helpers and the data cache
* (python hansen_data.py downloads Hansen's .dta files into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HANSEN_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hansen-data"
global h "`cache'"
