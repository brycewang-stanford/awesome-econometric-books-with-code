* Common set-up of the reference runs: the parity helpers and the data cache
* (python dea_data.py downloads the data and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DEA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/dea-data"
global csv "`cache'/csv"
