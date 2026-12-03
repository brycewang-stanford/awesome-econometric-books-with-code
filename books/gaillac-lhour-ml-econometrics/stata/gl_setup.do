* Common set-up of the reference runs: the parity helpers and the data cache
* (the chapter scripts write the data sets and simulated draws into it, as CSV).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env GL_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/gl-ml4e-data"
global gl "`cache'"
