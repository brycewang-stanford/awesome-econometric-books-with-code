* CORE Econ, Doing Economics -- common setup for the chapter do-files.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CORE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/doing-economics"
global ce "`cache'"
