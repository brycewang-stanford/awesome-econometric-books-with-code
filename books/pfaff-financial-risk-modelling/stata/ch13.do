* Pfaff, Financial Risk Modelling and Portfolio Optimization with R, Chapter 13 (ch13.do).
clear all
do pf_setup.do
parity_open ch13
local A DAX SMI CAC FTSE

* Listing 13.1: month ends of EuStockMarkets (87), sub-sample to June 1996 (61)
import delimited using "$csv/EuStockMarkets.csv", clear asdouble case(preserve)
gen month = floor(12 * time + 1e-4)
bysort month (obs): keep if _n == _N
sort month
gen t = _n
tsset t
display "months: " _N
foreach v of local A {
    quietly dfuller `v' if t <= 61, lags(1)
    scalar adf_`v' = r(Zt)
    quietly dfuller D.`v' if t <= 61, noconstant lags(1)
    scalar dadf_`v' = r(Zt)
    quietly dfgls `v' if t <= 61, maxlag(4) notrend
    matrix R = r(results)
    scalar ers_`v' = .
    forvalues i = 1/`=rowsof(R)' {
        if R[`i', 1] == 4 scalar ers_`v' = R[`i', 5]
    }
    quietly dfgls D.`v' if t <= 61, maxlag(4) notrend
    matrix R = r(results)
    forvalues i = 1/`=rowsof(R)' {
        if R[`i', 1] == 4 scalar ders_`v' = R[`i', 5]
    }
}
matrix list R
pnum ex13_1_adf DAX adf_DAX SMI adf_SMI CAC adf_CAC FTSE adf_FTSE
pnum ex13_1_ers DAX ers_DAX SMI ers_SMI CAC ers_CAC FTSE ers_FTSE
pnum ex13_1_dadf DAX dadf_DAX SMI dadf_SMI CAC dadf_CAC FTSE dadf_FTSE
pnum ex13_1_ders DAX ders_DAX SMI ders_SMI CAC ders_CAC FTSE ders_FTSE

vecrank `A' if t <= 61, lags(2) trend(constant) max
ereturn list
matrix L = e(lambda)
matrix M = e(max)
matrix list L
matrix list M
pnum ex13_1_jo lambda1 L[1,1] lambda2 L[1,2] lambda3 L[1,3] lambda4 L[1,4] max0 M[1,1] max1 M[1,2] max2 M[1,3] max3 M[1,4]

* Listing 13.2: VECM (rank 1, 2 lags in levels), one-step forecasts with 50% bands, windows ending in months 61..87
tsappend, add(1)
local z = invnormal(0.75)
forvalues k = 61/87 {
    quietly vec `A' if t <= `k', rank(1) lags(2) trend(constant)
    quietly fcast compute f_, step(1) replace
    foreach v of local A {
        local f = f_`v'[`k' + 1]
        local se = f_`v'_se[`k' + 1]
        local last = `v'[`k']
        local lo = `f' - `z' * `se'
        local up = `f' + `z' * `se'
        local r = 0
        if `lo' > `last' local r = (`lo' / `last' - 1) * 100
        if `up' < `last' local r = (`lo' / `last' - 1) * 100
        file write pfile "ex13_2_fcst,`v'_`k'," %21.0g (`f') ",0" _n
        file write pfile "ex13_2_se,`v'_`k'," %21.0g (`se') ",0" _n
        file write pfile "ex13_2_re,`v'_`k'," %21.0g (`r') ",0" _n
    }
}

* Listings 13.10-13.11: weekly FX (all ESCBFX dates), returns of the euro price of each currency, first 520 weeks
import delimited using "$csv/ESCBFX.csv", clear asdouble case(preserve)
gen d = date(date, "YMD")
quietly summarize d if dow(d) == 3
local w0 = r(min)
local w1 = r(max)
pweekly "$csv/ESCBFX.csv" `w0' `w1'
display "FX Wednesdays: " _N
local C AUD CAD CHF GBP HKD JPY USD
foreach c of local C {
    gen double p`c' = 1 / `c'
    gen double r`c' = (p`c' / p`c'[_n-1] - 1) * 100
}
drop in 1
gen t = _n
tsset t
local fc
foreach c of local C {
    quietly arch r`c' if t <= 520, arch(1) garch(1) $tight
    display "`c': ll = " %20.10f e(ll)
    local lc = lower("`c'")
    parch ex13_11_garch_`lc'
    tempvar h e
    quietly predict double `h' if t <= 520, variance
    quietly predict double `e' if t <= 520, residuals
    scalar s_`c' = sqrt(_b[ARCH:_cons] + _b[ARCH:L.arch] * `e'[520]^2 + _b[ARCH:L.garch] * `h'[520])
    local fc `fc' `c' s_`c'
}
pnum ex13_11_fcst `fc'

* Listing 13.14: weekly euro-denominated indices; Wednesdays of the FX dates up to the last index date
import delimited using "$csv/StockIndexAdjD.csv", clear asdouble case(preserve)
gen d = date(date, "YMD")
quietly summarize d
local pmax = r(max)
import delimited using "$csv/ESCBFX.csv", clear asdouble case(preserve)
gen d = date(date, "YMD")
quietly summarize d if dow(d) == 3 & d <= `pmax'
local w0 = r(min)
local w1 = r(max)
pweekly "$csv/ESCBFX.csv" `w0' `w1' `pmax'
tempfile fxw
quietly save `fxw'
pweekly "$csv/StockIndexAdjD.csv" `w0' `w1'
merge 1:1 d using `fxw', nogenerate
sort d
replace SP500 = SP500 / USD
replace N225 = N225 / JPY
replace FTSE100 = FTSE100 / GBP
replace HSI = HSI / HKD
local I SP500 N225 FTSE100 CAC40 GDAX HSI
local wk weeks _N
foreach v of local I {
    quietly summarize `v'
    local wk `wk' `v'_first `v'[1] `v'_last `v'[_N] `v'_mean `=r(mean)'
}
pnum ex13_14_weekly `wk'

* Listing 13.15: ARIMA(1,1,1) of the log levels, one-step return forecasts (x 100), every 50th window of 260 weeks
foreach v of local I {
    gen double l`v' = ln(`v')
}
gen t = _n
local nwin = _N - 259
forvalues s = 1(50)`nwin' {
    foreach v of local I {
        preserve
        quietly keep if t >= `s' & t <= `s' + 259
        quietly replace t = _n
        quietly tsset t
        quietly tsappend, add(1)
        * the likelihood often has two maxima; keep the best of the default
        * start and a 3 x 3 grid of starting values for (phi, theta)
        quietly arima l`v', arima(1,1,1) noconstant $tight
        local best = e(ll)
        matrix bb = e(b)
        quietly summarize D.l`v'
        local s0 = r(sd)
        foreach a in -0.7 0 0.7 {
            foreach m in -0.7 0 0.7 {
                capture quietly arima l`v', arima(1,1,1) noconstant $tight from(`a' `m' `s0', copy)
                if _rc == 0 & e(converged) == 1 & e(ll) > `best' + 1e-9 {
                    local best = e(ll)
                    matrix bb = e(b)
                }
            }
        }
        quietly arima l`v', arima(1,1,1) noconstant $tight from(bb, copy)
        display "ll `v'_`s' = " %20.10f e(ll)
        quietly predict double yf, y
        local re = (yf[261] - l`v'[260]) * 100
        file write pfile "ex13_15_arima,`v'_`s'," %21.0g (`re') ",0" _n
        restore
    }
}

parity_close
