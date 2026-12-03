* Brooks, Chapter 12 -- ARMA forecasting (ch12.do)
clear all
do bf_setup.do
parity_open ch12
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(500) vce(opg)
use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*(hp - hp[_n-1])/hp[_n-1]
drop in 1
gen m = mofd(month)
tsset m, monthly

foreach tag in insample full {
    if "`tag'" == "insample" arima dhp if m <= tm(2015m12), ar(1 2) $tight
    else arima dhp, ar(1 2) $tight
    parima sec12_1_ar2_`tag'
    predict double fs_`tag', y
    predict double fd_`tag', y dynamic(tm(2016m1))
    gen double es = (dhp - fs_`tag')^2 if m >= tm(2016m1)
    gen double ed = (dhp - fd_`tag')^2 if m >= tm(2016m1)
    quietly summarize es
    local rs = sqrt(r(mean))
    quietly summarize ed
    pnum sec12_2_rmse_`tag' static `rs' dynamic sqrt(r(mean))
    drop es ed
    local k = 0
    forvalues t = `=tm(2016m1)'/`=tm(2018m3)' {
        local ++k
        quietly summarize fs_`tag' if m == `t'
        pnum sec12_2_static_`tag' f`k' r(mean)
    }
    local k = 0
    forvalues t = `=tm(2016m1)'/`=tm(2018m3)' {
        local ++k
        quietly summarize fd_`tag' if m == `t'
        pnum sec12_2_dynamic_`tag' f`k' r(mean)
    }
}
parity_close
