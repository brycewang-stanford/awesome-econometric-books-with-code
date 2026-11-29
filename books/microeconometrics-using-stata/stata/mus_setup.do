* Common set-up of the reference runs: the parity helpers and the data cache
* (python mus_data.py downloads the authors' .dta files into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env MUS2_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/mus2-data"
global mus "`cache'"
