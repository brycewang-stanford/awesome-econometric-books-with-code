* tl_setup.do: paths and helpers for the tlverse handbook do-files.
* Run `python tlfit.py` first: it writes the data the do-files read.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
local c : env TLV_CACHE
if "`c'" == "" local c "~/.cache/tlv-data"
global tl "`c'/stata"
