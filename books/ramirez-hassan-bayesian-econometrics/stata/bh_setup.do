* Common set-up of the reference runs: the parity helpers and the data cache.
* `python ../bst_data.py` downloads the book's data and `python ../bhfit.py`
* writes the simulated data sets (NumPy draws) that both sides use.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BST_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bst-data"
global app "`cache'/DataApp"
global sim "`cache'/sim"
