* Békés and Kézdi, Chapter 18 -- forecasting from time series data (ch18.do).
* After the authors' ch18-swimmingpool-predict.do (from the daily aggregate
* swim_work.csv instead of the raw transactions) and ch18-pred-homeprices.do.
clear all
do bk_setup.do
parity_open ch18

* ---- 18.1 swimming pool: the daily workfile
import delimited using "$bk/swim_work.csv", clear asdouble
rename quantity quantity
generate date2 = date(date, "YMD")
drop date
rename date2 date
generate year=year(date)
generate month=month(date)
generate day=day(date)
generate dayofweek=dow(date)
recode dayofweek 0 = 7
generate weekend = (dayofweek==6 | dayofweek==7)
keep if year>=2010 & year<=2016
sort year month day
generate t=_n
generate natholiday = 0
replace natholiday = 1 if month==1 & day==1
replace natholiday = 2 if month==7 & day==14
replace natholiday = 3 if month==11 & day==11
replace natholiday = 4 if month==12 & day==25
replace natholiday = 5 if month==1 & dayofweek==1 & day>=15 & day<=21
replace natholiday = 6 if month==2 & dayofweek==1 & day>=15 & day<=21
replace natholiday = 7 if month==5 & dayofweek==1 & day>=25
replace natholiday = 8 if month==9 & dayofweek==1 & day<=7
replace natholiday = 9 if month==10 & dayofweek==1 & day>=8 & day<=14
replace natholiday = 10 if month==11 & dayofweek==4 & day>=25
generate school_off=0
replace school_off = 1 if  (day>15 & month==5 & day <=30)
replace school_off = 1 if (month==6 |  month==7)
replace school_off = 1 if (day<15 & month==8 )
replace school_off = 1 if (day>20 & month==12 )
quietly summarize quantity
local N = r(N)
local mean = r(mean)
local sd = r(sd)
local min = r(min)
local max = r(max)
quietly count if school_off==1
local so = r(N)
quietly count if natholiday>0
pnum ex18_1_summ N_quantity `N' mean_quantity `mean' sd_quantity `sd' min_quantity `min' max_quantity `max' school_off `so' holidays r(N)
pstat ex18_1_by_month quantity, stats(mean) by(month)
pstat ex18_1_by_dow quantity, stats(mean) by(dayofweek)
tempfile swim
save `swim'

local M1 t i.month
local M2 t i.month i.dayofweek
local M3 t i.month i.dayofweek i.natholiday
local M4 t i.month i.dayofweek i.natholiday i.school_off##i.dayofweek
local M5 t i.month i.dayofweek i.natholiday i.school_off##i.dayofweek i.weekend##i.month
forvalues i=1/5 {
    local s = 0
    forvalues y=2010/2015 {
        quietly regress quantity `M`i'' if year!=`y'
        quietly predict yhat
        quietly generate sq_error = (quantity - yhat)^2
        quietly summarize sq_error if year==`y'
        local s = `s' + r(mean)
        drop yhat sq_error
    }
    pnum ex18_1_cv M`i' sqrt(`s'/6)
}
preserve
generate lnq = ln(quantity)
keep if year>=2010 & year<=2015
local s = 0
forvalues y=2010/2015 {
    quietly regress lnq `M4' if year!=`y'
    quietly predict yhat
    local sig = e(rmse)
    quietly replace yhat = exp(yhat) * exp(`sig'^2/2)
    quietly generate sq_error = (quantity - yhat)^2
    quietly summarize sq_error if year==`y'
    local s = `s' + r(mean)
    drop yhat sq_error
}
pnum ex18_1_cv M6 sqrt(`s'/6)
restore
regress quantity `M5' if year>=2010 & year<=2015
predict yhat if year==2016
generate sqerror = (quantity - yhat)^2 if year==2016
egen mse_mo = mean(sqerror) if year==2016, by(month)
egen q_mo = mean(quantity) if year==2016, by(month)
generate rmse_mo_norm = sqrt(mse_mo)/q_mo
forvalues m=1/12 {
    quietly summarize rmse_mo_norm if month==`m'
    pnum ex18_1_rmse_month m`m' r(mean)
}
quietly summarize sqerror
pnum ex18_1_holdout rmse sqrt(r(mean))

* ---- 18.2 Case-Shiller, Los Angeles
import delimited "$bk/homeprices-data-2000-2018.csv", varnames(1) clear asdouble
generate t=_n
generate ym = ym(year,month)
tsset ym
generate p = pn
generate u = us
generate emp = emps
generate dp = D.p
generate lnp = ln(p)
generate dlnp = D.lnp
generate du = d.u
generate lnemp = ln(emp)
generate dlnemp = D.lnemp
quietly tab month, gen(mo)
tempfile all
save `all'
keep if year>=2000 & year<=2017
foreach v in p dp u emp {
    quietly summarize `v'
    pnum ex18_2_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max)
}
generate holdout = year==2017
generate workset = year!=2017
forvalues y = 2013/2016 {
    local fold=`y'-2012
    generate test`fold'=year==`y'
    generate train`fold' = year<=`y'-1 & year>=`y'-13
}
generate d2lnp = d.dlnp
forvalues fold = 1/4 {
    * M1
    quietly regress p t i.month if train`fold'==1
    quietly predict phat
    quietly generate errsq = (p-phat)^2
    quietly summarize errsq if test`fold'==1
    local M1_f`fold' = sqrt(r(mean))
    drop phat errsq
    quietly summarize ym if test`fold'==1 & month==1
    local start = r(mean)
    * M2: ARIMA(1,1,2). tsfine.ado: arima's last steps with accurate derivatives (flat likelihoods)
    quietly tsfine arima dp if train`fold'==1, ar(1) ma(1/2)
    quietly predict dphat, dynamic(`start')
    quietly generate phat = p[_n-1] + dphat if test`fold'==1 & month==1
    quietly replace phat = phat[_n-1] + dphat if test`fold'==1 & month>=2 & month<=12
    quietly generate errsq = (p-phat)^2 if test`fold'==1
    quietly summarize errsq if test`fold'==1
    local M2_f`fold' = sqrt(r(mean))
    drop phat dphat errsq
    * M3
    quietly tsfine arima dp mo2-mo12 if train`fold'==1, ar(1)
    quietly predict dphat, dynamic(`start')
    quietly generate phat = p[_n-1] + dphat if test`fold'==1 & month==1
    quietly replace phat = phat[_n-1] + dphat if test`fold'==1 & month>=2 & month<=12
    quietly generate errsq = (p-phat)^2 if test`fold'==1
    quietly summarize errsq if test`fold'==1
    local M3_f`fold' = sqrt(r(mean))
    drop phat dphat errsq
    * M4
    quietly tsfine arima p mo2-mo12 t if train`fold'==1, ar(1/2)
    quietly predict phat, dynamic(`start')
    quietly generate errsq = (p-phat)^2
    quietly summarize errsq if test`fold'==1
    local M4_f`fold' = sqrt(r(mean))
    drop phat errsq
    * M5
    quietly regress dp t mo2-mo12 if train`fold'==1
    quietly predict dphat
    quietly generate phat = p[_n-1] + dphat if test`fold'==1 & month==1
    quietly replace phat = phat[_n-1] + dphat if test`fold'==1 & month>=2 & month<=12
    quietly generate errsq = (p-phat)^2 if test`fold'==1
    quietly summarize errsq if test`fold'==1
    local M5_f`fold' = sqrt(r(mean))
    drop phat dphat errsq
    * M6
    quietly regress d2lnp mo2-mo12 if train`fold'==1
    quietly predict d2lnphat
    quietly generate dlnphat = dlnp[_n-1] + d2lnphat if test`fold'==1 & month==1
    quietly replace dlnphat = dlnphat[_n-1] + d2lnphat if test`fold'==1 & month>=2 & month<=12
    quietly generate lnphat = lnp[_n-1] + dlnphat if test`fold'==1 & month==1
    quietly replace lnphat = lnphat[_n-1] + dlnphat if test`fold'==1 & month>=2 & month<=12
    quietly generate temp = (lnphat-lnp)^2 if test`fold'==1
    quietly summarize temp if test`fold'==1
    local sig=r(mean)
    quietly generate phat = exp(lnphat) * exp(`sig'^2/2)
    quietly generate errsq = (p-phat)^2 if test`fold'==1
    quietly summarize errsq if test`fold'==1
    local M6_f`fold' = sqrt(r(mean))
    drop d2lnphat dlnphat lnphat temp phat errsq
    * M7: VAR
    quietly var dp du dlnemp if train`fold'==1, lags(1) exog(mo*)
    estimates store var`fold'
    forecast create var`fold', replace
    forecast estimates var`fold'
    forecast exogenous mo2-mo12
    forecast identity p = L.p + dp
    quietly forecast solve, prefix(yhat) begin(`start')
    quietly generate errsq = (p-yhatp)^2 if test`fold'==1
    quietly summarize errsq if test`fold'==1
    local M7_f`fold' = sqrt(r(mean))
    drop yhat* errsq
}
forvalues m=1/7 {
    forvalues fold=1/4 {
        pnum ex18_2_cv M`m'_f`fold' `M`m'_f`fold''
    }
}
forvalues m=1/7 {
    pnum ex18_2_cv M`m'_cv sqrt((`M`m'_f1'^2+`M`m'_f2'^2+`M`m'_f3'^2+`M`m'_f4'^2)/4)
}

* holdout 2017 (M4 on 2000-2016), and 2018 (M4 on 2000-2017)
quietly tsfine arima p mo2-mo12 t if workset==1, ar(1/2)
quietly summarize ym if holdout==1 & month==1
predict phat, dynamic(`r(mean)')
generate errsq = (p-phat)^2 if holdout==1
quietly summarize errsq
local r17 = sqrt(r(mean))
use `all', clear
generate holdout = year==2018
quietly tsfine arima p mo2-mo12 t if year!=2018, ar(1/2)
quietly summarize ym if holdout==1 & month==1
predict phat, dynamic(`r(mean)')
generate errsq = (p-phat)^2 if holdout==1
quietly summarize errsq
pnum ex18_2_holdout rmse_2017 `r17' rmse_2018 sqrt(r(mean))

parity_close
