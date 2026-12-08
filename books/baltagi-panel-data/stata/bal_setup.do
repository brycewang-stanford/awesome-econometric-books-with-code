* Common set-up of the reference runs: the parity helpers and the data cache
* (python bal_data.py downloads the book's data and writes CSV copies of the
* analysis files there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BALTAGI_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/baltagi-data"
global csv "`cache'/csv"
