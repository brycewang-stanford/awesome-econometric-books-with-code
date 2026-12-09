* Common set-up of the reference runs: the parity helpers and the data cache.
* python tsa_data.py writes the CSV copies of the TSA data to <cache>/csv;
* simulated draws are in <cache>/sim, written by the chapter scripts (run the
* script of a chapter before its do-file).
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env TSA_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/tsa-data"
global csv "`cache'/csv"
global sim "`cache'/sim"

* arima and arch stop their default iterations short of the maximum of the
* likelihood; Newton-Raphson with tight tolerances reaches it (a tighter
* nrtolerance cannot be met in floating point). With technique(nr) the
* standard errors are the observed information (OIM), as R's arima reports.
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)

capture program drop tsaload
program define tsaload
    * tsaload <name>: one of the CSV files of tsa_data.py, tsset on t
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    tsset t
end

capture program drop simload
program define simload
    * simload <name>: draws written by a chapter script, tsset on t = 1..n
    import delimited using "$sim/`1'.csv", clear asdouble case(preserve)
    generate t = _n
    tsset t
end

capture program drop armaat
program define armaat
    * armaat (<values>) <arima options>: an ARMA model held at the parameters
    * (arima of a dummy white-noise series with from(, copy) iterate(0)), so
    * that e(b) holds them for estat acplot and psdensity; the data play no
    * role. The values are in the order of e(b), sigma last.
    gettoken b 0 : 0, match(paren)
    tempname B
    matrix `B' = (`b')
    clear
    quietly set obs 300
    quietly generate t = _n
    quietly tsset t
    set seed 1
    quietly generate double y = rnormal()
    quietly arima y, noconstant `0' from(`B', copy) iterate(0)
    matrix list e(b)
end
