* Common set-up of the reference runs: the parity helpers and the data cache
* (python aed_data.py downloads the book's data into it; the files keep
* their published names, AED_HOUSE.DTA, ...).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env AED_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/aed-data"
global dd "`cache'"
