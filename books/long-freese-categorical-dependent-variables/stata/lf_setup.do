* Common set-up of the reference runs: the parity helpers and the data cache
* (python lf_data.py downloads the book's data into it). The book's own
* SPost13 commands (mtable, mchange, fitstat, listcoef, brant, mlogtest, ...)
* must be installed: net install spost13_ado, from(<a copy of Long's site>).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env SPOST13_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/spost13"
global lf "`cache'"
