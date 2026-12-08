* Common set-up of the reference runs: the parity helpers and the data cache
* (python dcm_data.py downloads the book's data and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DCM_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/dcm-data"
global csv "`cache'/csv"
set type double
