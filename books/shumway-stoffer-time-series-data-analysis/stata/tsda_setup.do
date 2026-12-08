* Common set-up of the reference runs: the parity helpers and the data cache.
* python tsda_data.py downloads astsa's data and writes the series the
* do-files read as CSV files to <cache>/csv; simulated draws are in
* <cache>/sim, written by the chapter scripts (run them first).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env TSDA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/tsda-data"
global csv "`cache'/csv"
global sim "`cache'/sim"

* arima's default convergence criterion stops short of the maximum of the
* likelihood; Newton-Raphson with tight tolerances reaches it (vce(opg)
* keeps arima's default standard errors, as sp.arima's default does).
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(opg)

capture program drop tsload
program define tsload
    * tsload <name>: one of the CSV files of tsda_data.py, tsset on t
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    tsset t
end

capture program drop simload
program define simload
    * simload <name>: a simulated draw written by a chapter script, tsset on t
    import delimited using "$sim/`1'.csv", clear asdouble case(preserve)
    capture confirm variable t
    if _rc generate t = _n
    tsset t
end
