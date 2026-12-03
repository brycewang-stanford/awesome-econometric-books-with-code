* Common set-up of the reference runs: the parity helpers and the data cache
* (python cml_data.py downloads the book's data into it; the chapter scripts
* write their random draws, splits and fold labels to <cache>/sim).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env CAUSALML_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/causalml-data"
global cm "`cache'"
global sim "`cache'/sim"
