* Common set-up of the reference runs: the parity helpers and the data cache
* (python dg_data.py downloads the authors' data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DOGAN_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/dogan-data"
global dg "`cache'"
