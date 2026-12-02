* Common set-up of the reference runs: the parity helpers and the data cache
* (python cq_data.py downloads the author's data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CQ2E_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/cq2e-data"
global cq "`cache'"
