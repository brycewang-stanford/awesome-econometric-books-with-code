* Common set-up of the reference runs: the parity helpers and the data cache.
* The chapter scripts download the book's data into ~/.cache/ffe-data (or
* $FFE_CACHE) and write the files Stata reads (assignment matrices, simulated
* data) to its sim/ folder: run the Python chapter script before its do-file.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env FFE_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ffe-data"
global data "`cache'"
global sim "`cache'/sim"
