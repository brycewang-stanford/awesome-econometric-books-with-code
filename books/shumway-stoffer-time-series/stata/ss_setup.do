* Common set-up of the reference runs: the parity helpers and the data cache.
* python ss_data.py downloads astsa's data and writes them as CSV files to
* the cache (<cache>/csv); simulated draws are in <cache>/sim, written by the
* chapter scripts.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env SS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/shumway-stoffer-data"
global csv "`cache'/csv"
global sim "`cache'/sim"

* arima's default convergence criterion stops short of the maximum of the
* likelihood; Newton-Raphson with tight tolerances reaches it (vce(opg) keeps
* the default standard errors).
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)

capture program drop ssload
program define ssload
    * ssload <name>: one of the CSV files of ss_data.py, tsset on t
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    tsset t
end
