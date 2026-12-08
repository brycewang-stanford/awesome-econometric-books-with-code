* Common set-up of the reference runs: the parity helpers and the CSV copies
* of the data (python hrpa_data.py writes them into <cache>/csv).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HRPA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hrpa-data"
global csv "`cache'/csv"
