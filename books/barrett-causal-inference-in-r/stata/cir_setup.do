* Common set-up of the reference runs: the parity helpers and the data cache
* (python cir_data.py downloads the book's data into it; the chapter scripts
* write their simulated draws to $cir/sim).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CIR_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/cir-data"
global cir "`cache'"
