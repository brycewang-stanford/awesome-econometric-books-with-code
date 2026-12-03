* Common set-up of the reference runs: the parity helpers and the data cache
* (python bk_data.py downloads the book's data into it). The book's do-files
* read ${ITSUS_DATA}; here that is the cache.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BECKETTI_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/becketti-data"
global ITSUS_DATA "`cache'"
global sim "`cache'/sim"
