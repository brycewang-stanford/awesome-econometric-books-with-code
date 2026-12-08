* Common set-up of the reference runs: the parity helpers and the data.
* python hy_data.py downloads hayashir's CSV files into the cache first.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HAYASHI_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/hayashi-data"
global csv "`cache'/hayashir"
