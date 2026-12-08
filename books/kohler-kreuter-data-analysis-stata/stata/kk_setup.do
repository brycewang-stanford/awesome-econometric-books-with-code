* Common set-up of the reference runs: the parity helpers and the data cache
* (python daus_data.py downloads the book's data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DAUS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/daus-data"
global dd "`cache'"
