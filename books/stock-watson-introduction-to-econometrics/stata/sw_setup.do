* Common set-up of the reference runs: the parity helpers and the data cache
* (python sw_data.py downloads the authors' data into it).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env SW4_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/sw4e-data"
global sw "`cache'/SW_4E_Replication_Data"
