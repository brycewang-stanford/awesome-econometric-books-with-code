* Common set-up of the reference runs: the parity helpers and the data cache.
* python ham_data.py downloads RcompHam94's data and writes CSV copies to the
* cache (<cache>/csv); simulated draws are in <cache>/sim, written by the
* chapter scripts.
version 18
set more off
set varabbrev off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env HAM_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/ham-data"
global csv "`cache'/csv"
global sim "`cache'/sim"
* Newton-Raphson with tight tolerances: Stata's arima/arch stop their default
* iterations short of the maximum of the likelihood.
global tight technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100) vce(oim)

capture program drop hamq
program define hamq
    * hamq <name>: a quarterly CSV of ham_data.py, tsset on a quarterly date
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    gen q = yq(year, period)
    format q %tq
    tsset q
end

capture program drop hamm
program define hamm
    * hamm <name>: a monthly CSV of ham_data.py, tsset on a monthly date
    import delimited using "$csv/`1'.csv", clear asdouble case(preserve)
    gen m = ym(year, period)
    format m %tm
    tsset m
end
