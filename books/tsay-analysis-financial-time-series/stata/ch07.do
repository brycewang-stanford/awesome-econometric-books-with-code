* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 7 (ch07.do).
clear all
do af_setup.do
parity_open ch07

capture program drop pfc
program define pfc
    * pfc <id> [t]: one-step forecasts of the mean and variance at T+1 and the
    * 5% and 1% quantiles of the forecast distribution (normal, or t scaled to unit variance)
    args id dist
    tempvar yh hh
    quietly predict double `yh', y
    quietly predict double `hh', variance
    local m = `yh'[_N]
    local v = `hh'[_N]
    if "`dist'" == "t" {
        local nu = 2 + exp(_b[lndfm2:_cons])
        local q05 = invt(`nu', 0.05) * sqrt((`nu' - 2) / `nu')
        local q01 = invt(`nu', 0.01) * sqrt((`nu' - 2) / `nu')
    }
    else {
        local q05 = invnormal(0.05)
        local q01 = invnormal(0.01)
    }
    pnum `id' mean `m' var `v' var05 `m'+sqrt(`v')*(`q05') var01 `m'+sqrt(`v')*(`q01')
end

import delimited using "$csv/d-ibm6298.csv", clear asdouble
gen double r = ln(1 + rtn)
gen t = _n
tsset t
arch r, ar(1/2) arch(1) garch(1) $tight
parch ex7_3_garch
tsappend, add(1)
pfc ex7_3_forecast
drop in L

arch r, ar(1/2) arch(1) garch(1) distribution(t) $tight
parch ex7_3_garch_t
tsappend, add(1)
pfc ex7_3_forecast_t t

parity_close
