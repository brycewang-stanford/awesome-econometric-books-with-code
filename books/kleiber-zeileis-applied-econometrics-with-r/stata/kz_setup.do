* Common set-up of the reference runs: the parity helpers and the data cache
* (python kz_data.py downloads the data and writes the CSV files read here).
version 18
set more off
set type double
set graphics off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env KZ_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/kz-aer-data"
global kz "`cache'"
capture program drop kzload
program define kzload
    args name
    import delimited using "$kz/`name'.csv", clear asdouble case(preserve) varnames(1) encoding(utf-8)
    * integers too: a later replace with a fraction must not store a float
    quietly ds, has(type numeric)
    if "`r(varlist)'" != "" quietly recast double `r(varlist)'
end
