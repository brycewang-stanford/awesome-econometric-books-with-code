* Common set-up of the reference runs: parity helpers and the data cache
* (python psa_data.py downloads the book's data there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env PSA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/psa-data"
global psa "`cache'"
