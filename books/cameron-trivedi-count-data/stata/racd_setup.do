* Common set-up of the reference runs: the parity helpers and the data cache.
* python racd_data.py downloads the authors' .dta files into the cache, and
* the chapter scripts write the simulated data sets there (python chNN_*.py
* before the do-file of a chapter with simulated data).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env RACD_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/racd-data"
global racd "`cache'"
