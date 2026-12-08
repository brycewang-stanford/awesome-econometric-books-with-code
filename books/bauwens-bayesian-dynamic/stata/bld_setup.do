* Common set-up of the reference runs: the parity helpers, the data cache
* (python bld_data.py downloads the book's data and writes CSV copies there,
* with the shared random numbers rand_<name>.csv) and the Mata helpers.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BLD_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bld-data"
global csv "`cache'/csv"
* Newton-Raphson with tight tolerances for arch (as in the Tsay port)
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)
do bld_mata.do
