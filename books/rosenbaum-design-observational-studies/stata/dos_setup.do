* Common set-up of the reference runs: parity helpers and the CSV copies of
* the data (python dos_data.py writes them to <cache>/csv).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env DOS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/dos-data"
global csv "`cache'/csv"
