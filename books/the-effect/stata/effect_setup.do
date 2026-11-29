* Common set-up of the reference runs: the parity helpers and the data cache
* (python effect_data.py downloads the causaldata files and makes the random
* draws). Also saves a copy of Stata's auto data for the Python script.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env EFFECT_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/effect-data"
global fx "`cache'"
capture confirm file "$fx/auto.dta"
if _rc {
    preserve
    sysuse auto, clear
    save "$fx/auto.dta"
    restore
}
