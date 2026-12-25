* Brooks, Chapter 13 -- simple exponential smoothing (ch13.do)
clear all
do bf_setup.do
parity_open ch13
use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*(hp - hp[_n-1])/hp[_n-1]
drop in 1
gen m = mofd(month)
tsset m, monthly
keep if m <= tm(2015m12)
* tssmooth's own search stops short of the minimum: tsspolish.ado carries it on
tssmooth exponential double sm = dhp, forecast(27)
tsspolish dhp, method(exponential) start(`r(alpha)')
local best `r(parms)'
drop sm
tssmooth exponential double sm = dhp, forecast(27) parms(`best')
pnum sec13_1_ses a r(alpha) s0 r(s1_0) rss r(rss) rmse r(rmse)
psc sec13_1_forecast sm[_N]
parity_close
