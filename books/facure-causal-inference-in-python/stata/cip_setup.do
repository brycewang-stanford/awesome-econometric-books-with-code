* Common set-up of the reference runs: the parity helpers and the data cache
* (python cip_data.py downloads the book's data into it; the chapter scripts
* write their simulated draws to $cip/sim).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env FACURE_CIP_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/facure-cip-data"
global cip "`cache'"
