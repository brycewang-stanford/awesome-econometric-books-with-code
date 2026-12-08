* Common set-up of the reference runs: the parity helpers, the authors' cmed
* module (the pinned copy in original/cmed, not a net install) and the data
* cache (python cma_data.py downloads the book's .dta files there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
adopath ++ "`c(pwd)'/../original/cmed"
local cache : env CMA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/cma-data"
global data "`cache'"
global C female black hispan paredu parprof parinc_prank famsize afqt3
