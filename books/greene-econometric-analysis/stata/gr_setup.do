* Common set-up of the reference runs: the parity helpers and the data cache
* (python gr_data.py downloads Greene's tables and writes CSV copies there).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env GREENE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/greene-data"
global csv "`cache'/csv"

capture program drop grload
program define grload
    * grload F4.1: table F4.1 as Greene's variable names, in double precision
    args t
    local f = subinstr("`t'", ".", "_", .)
    import delimited using "$csv/`f'.csv", clear asdouble case(preserve)
end
