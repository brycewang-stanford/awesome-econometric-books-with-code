* Common set-up of the reference runs: the parity helpers and the data cache
* (python mma_data.py downloads and unpacks the authors' zip into it).
version 18
set more off
set type double
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env MMA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/mma-data"
global mma "`cache'"
