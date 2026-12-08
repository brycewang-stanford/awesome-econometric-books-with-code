* Common set-up of the reference runs: the parity helpers and the data cache
* (python iep_data.py downloads evaluation.dta and writes the random draws
* of Chapter 8 as CSV files there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env IEP_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/iep-data"
global data "`cache'/evaluation.dta"
global csv "`cache'/csv"
* the eleven controls of the World Bank do-file, in its order
global X age_hh age_sp educ_hh educ_sp female_hh indigenous hhsize dirtfloor bathroom land hospital_distance
