* Common set-up of the reference runs: the parity helpers and the data cache
* (python bk_data.py downloads the authors' data from OSF into it).
version 18
set more off
* new variables are doubles (the authors' do-files store floats; the Python
* side computes in double precision)
set type double
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BEKES_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bekes-kezdi-data"
global bk "`cache'"
