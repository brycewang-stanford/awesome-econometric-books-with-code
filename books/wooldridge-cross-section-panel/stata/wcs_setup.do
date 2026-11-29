* Common set-up of the reference runs: the parity helpers and the data cache
* (python wcs_data.py downloads the book's .dta files into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env WCS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/wcs-data"
global wcs "`cache'"
