* Common set-up of the reference runs: the parity helpers and the data cache
* (python hk_data.py downloads the data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HANCK_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hanck-data"
global hk "`cache'"
