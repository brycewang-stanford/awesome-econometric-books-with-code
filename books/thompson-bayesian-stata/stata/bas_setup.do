* Common set-up of the reference runs: parity helpers and the data cache
* (python bas_data.py downloads the book's data and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BAS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bas-data"
global bas "`cache'"
global csv "`cache'/csv"
