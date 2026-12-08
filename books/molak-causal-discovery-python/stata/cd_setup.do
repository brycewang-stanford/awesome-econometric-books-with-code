* Common set-up of the reference runs: the parity helpers and the data cache.
* Run the chapter scripts (python chNN_*.py) first: they download the book's
* data and write the simulated data to <cache>/sim.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CIDP_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/cidp-data"
global data "`cache'"
global sim "`cache'/sim"
