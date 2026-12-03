* Paccagnini, Macroeconometrics, Chapter 9 -- the linear ("VAR") benchmark of
* empirical_example_ML_forecasting.py: direct h-step OLS forecasts,
* expanding window, the last 60 targets out of sample.
clear all
do pa_setup.do
parity_open ch09

import delimited using "$pa/fred3.csv", clear asdouble
drop if missing(fedfunds)
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(gdpdef) - ln(L.gdpdef))
keep if inrange(q, tq(1954q4), tq(2025q3))
generate tt = _n
tsset tt
local T = _N
foreach y in gdp_growth inflation {
    foreach h in 1 4 {
        capture drop Y fc lo hi
        generate double Y = F`h'.`y'
        generate double fc = .
        generate double lo = .
        generate double hi = .
        local n = `T' - `h' - 4 + 1
        local T0 = `n' - 60
        forvalues t = 0/59 {
            quietly regress Y L(0/3).(gdp_growth inflation fedfunds) in 4/`=3+`T0'+`t''
            local r = 4 + `T0' + `t'
            quietly predict double yh in `r', xb
            quietly replace fc = yh in `r'
            quietly replace lo = yh - invnormal(0.95)*e(rmse) in `r'
            quietly replace hi = yh + invnormal(0.95)*e(rmse) in `r'
            drop yh
        }
        quietly generate double e = Y - fc
        quietly generate double e2 = e^2
        quietly generate double ae = abs(e)
        quietly generate byte cv = (Y >= lo & Y <= hi) if !missing(fc)
        quietly generate double w = hi - lo
        foreach v in e2 ae cv w fc {
            quietly summarize `v'
            scalar m_`v' = r(mean)
        }
        pnum ex9_1_ols_`y' rmse_h`h' sqrt(m_e2) mae_h`h' m_ae cover_h`h' m_cv width_h`h' m_w mean_fc_h`h' m_fc
        drop e e2 ae cv w
    }
}
parity_close
