* Common set-up of the reference runs: the parity helpers and the data cache
* (python bm_data.py downloads the book's data and Stata's example data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env IMEUS2_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/imeus2"
global im "`cache'"
global wu "`cache'/webuse"
