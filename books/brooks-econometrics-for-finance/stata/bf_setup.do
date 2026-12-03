* Common set-up of the reference runs: the parity helpers and the data cache
* (python bf_data.py downloads the book's data there and writes each sheet
* as <name>.dta, numbers as doubles and dates as Stata daily dates).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BROOKS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/brooks-data"
global bf "`cache'"
