* Common set-up of the reference runs for Pfaff, Analysis of Integrated and
* Cointegrated Time Series with R: the parity helpers and the data cache
* (python urca_data.py writes the CSV copies; the chapter scripts write the
* simulated draws to <cache>/sim before the do-files read them).
* SSC packages used: kpss (ch05), zandrews (ch06).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env URCA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/urca-data"
global csv "`cache'/csv"
global sim "`cache'/sim"
* tight convergence for arima/arch (see PORTING.md)
global tight "technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)"
