* Common set-up of the reference runs: the parity helpers and the data cache
* (python dd_data.py unpacks the book's four data sets into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DCDH_DID_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/dcdh-did-data"
global dd "`cache'"
