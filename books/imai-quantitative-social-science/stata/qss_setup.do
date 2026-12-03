* Common set-up of the reference runs: the parity helpers and the data cache
* (python qss_data.py downloads the data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env QSS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/qss-data"
global qss "`cache'"
