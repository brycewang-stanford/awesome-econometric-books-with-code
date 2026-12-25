* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 7 (ch07.do).
clear all
do af_setup.do
parity_open ch07

capture program drop pfc
program define pfc
    * pfc <id> [t|t#]: one-step forecasts of the mean and variance at T+1 and the
    * 5% and 1% quantiles of the forecast distribution (normal, or t scaled to unit variance)
    args id dist
    tempvar yh hh
    quietly predict double `yh', y
    quietly predict double `hh', variance
    local m = `yh'[_N]
    local v = `hh'[_N]
    if substr("`dist'", 1, 1) == "t" {
        * "t": nu estimated (lndfm2); "t5": nu fixed at 5
        if "`dist'" == "t" local nu = 2 + exp(_b[lndfm2:_cons])
        else local nu = real(substr("`dist'", 2, .))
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

* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch r, ar(1/2) arch(1) garch(1) distribution(t) $tight
parch ex7_3_garch_t
tsappend, add(1)
pfc ex7_3_forecast_t t
drop in L

* the book's models: lag 2 only in the mean; t with 5 degrees of freedom
arch r, ar(2) arch(1) garch(1) $tight
parch ex7_3_garch_lag2
tsappend, add(1)
pfc ex7_3_forecast_lag2
drop in L
arch r, ar(2) arch(1) garch(1) distribution(t 5) $tight
parch ex7_3_garch_t5
pnum ex7_3_garch_t5_ll ll e(ll)
tsappend, add(1)
pfc ex7_3_forecast_t5 t5
drop in L

* 7.2 RiskMetrics: IGARCH(1,1) without mean or constant
constraint 1 [ARCH]L.arch + [ARCH]L.garch = 1
constraint 2 [ARCH]_cons = 0
arch r, noconstant arch(1) garch(1) constraints(1 2) $tight
parch sec7_2_riskmetrics
tsappend, add(1)
pfc sec7_2_riskmetrics_forecast

parity_close
