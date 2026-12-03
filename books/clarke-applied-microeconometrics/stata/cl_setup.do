* Common set-up of the reference runs: the parity helpers and the data cache
* (python cl_data.py downloads the author's data into it; python cl_sim.py
* writes the random draws that Python and Stata share).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CLARKE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/clarke-data"
global cl "`cache'"
global sim "`cache'/sim"
