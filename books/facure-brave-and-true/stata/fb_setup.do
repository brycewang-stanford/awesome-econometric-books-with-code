* Common set-up of the reference runs: the parity helpers and the data cache
* (python fb_data.py downloads the book's data into it; the chapter scripts
* write their simulated draws and train/test splits to $fb/sim).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env FACURE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/facure-data"
global fb "`cache'"
