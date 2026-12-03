* Common setup of the Coding for Economists do-files: run from stata/.
* The data come from ../tc_data.py (python tc_data.py fills the cache).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env TURRELL_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/turrell-coding"
global tc "`cache'"
