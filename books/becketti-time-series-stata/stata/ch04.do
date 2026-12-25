* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 4 --
* first forecasts: forecast-1.do, forecast-1a.do, and the Holt-Winters
* forecasts of gdp-1.do and gdp-4.do, and the seasonal Holt-Winters forecasts
* of forecast-2b.do.
clear all
do bk_setup.do
parity_open ch04

* hwinters stops its search early by default; tighter tolerances come close to
* the optimum. It searches on the logit scale, which cannot reach a bound (alpha = 1
* in gdp-1.do and gdp-4.do, beta = 0 in the back-test): tsspolish.ado carries on.
global tight tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12) iterate(1000)

capture program drop perr
program define perr
    args id v
    tempvar sq
    quietly generate double `sq' = `v'^2
    quietly summarize `v'
    local mean = r(mean)
    local N = r(N)
    quietly summarize `sq'
    pnum `id' mean `mean' rmse sqrt(r(mean)) N `N'
end

* 4.1  forecast-1.do, forecast-1a.do
use "$ITSUS_DATA/monthly", clear
keep date unrate
keep if !missing(unrate)
tsset
tssmooth exponential ewma = unrate, parms(0.9)
generate apr = ewma[736] if _n>736
generate dec = ewma[744] if _n>744
generate aprres = apr - unrate
generate decres = dec - unrate
generate oneewma = ewma - unrate
generate onenoch = unrate[_n-1] - unrate
generate sqewma = oneewma^2
generate sqnoch = onenoch^2
tssmooth dexponential dewma = unrate if date<tm(2009m5), parms(0.5) forecast(35)
generate dapr = dewma if date>tm(2009m4)
drop dewma
tssmooth dexponential dewma = unrate if date<tm(2010m1), parms(0.5) forecast(27)
generate ddec = dewma if date>tm(2009m12)
generate daprres = dapr - unrate
generate ddecres = ddec - unrate
drop dewma
tssmooth dexponential dewma = unrate, parms(0.5)
generate onedewma = dewma - unrate
generate sqdewma = onedewma^2
generate int etenth = 10*oneewma
generate int dtenth = 10*onedewma
generate int ntenth = 10*onenoch
perr sec4_1_apr aprres
perr sec4_1_dec decres
perr sec4_1_dapr daprres
quietly summarize dapr
local f = dapr[`=_N'-r(N)+1]
pnum sec4_1_dapr first `f' last dapr[_N]
perr sec4_1_ddec ddecres
quietly summarize ddec
local f = ddec[`=_N'-r(N)+1]
pnum sec4_1_ddec first `f' last ddec[_N]
tssmooth hwinters hw = unrate if date<tm(2009m5), parms(0.8 0.3) forecast(35)
generate hapr = hw if date>tm(2009m4)
drop hw
tssmooth hwinters hw = unrate if date<tm(2010m1), parms(0.8 0.3) forecast(27)
generate hdec = hw if date>tm(2009m12)
foreach v in hapr hdec {
    quietly summarize `v'
    local f = `v'[`=_N'-r(N)+1]
    pnum sec4_1_`v' first `f' last `v'[_N] mean r(mean)
}
count
local N = r(N)
foreach v in ewma dewma noch {
    quietly summarize sq`v'
    pnum sec4_1_rmse `v' sqrt(r(mean))
}
foreach v in ewma dewma noch {
    quietly count if sq`v' < 0.04
    pnum sec4_1_share_small `v' 100*r(N)/`N'
}
foreach v in e d n {
    quietly count if abs(`v'tenth) < 2
    pnum sec4_1_share_tenth `v' 100*r(N)/`N'
}
foreach v in e d n {
    quietly summarize `v'tenth
    pnum sec4_1_tenth `v'_mean r(mean) `v'_std r(sd) `v'_min r(min) `v'_max r(max)
}

* 4.2  gdp-1.do, gdp-4.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
tssmooth hwinters hw = lrgdp, forecast(12) $tight
tsspolish lrgdp, method(hwinters) start(`r(alpha)' `r(beta)')
local best `r(parms)'
drop hw
tssmooth hwinters hw = lrgdp, forecast(12) parms(`best')
pnum sec4_3_gdp1_parms a r(alpha) b r(beta)
local T = r(N)
foreach h in 1 4 8 12 {
    pnum sec4_3_gdp1 h`h' hw[`T'+`h']
}
drop hw
tssmooth hwinters hw = lrgdp if date<tq(2002q2), forecast(40) $tight
tsspolish lrgdp if date<tq(2002q2), method(hwinters) start(`r(alpha)' `r(beta)')
local best `r(parms)'
drop hw
tssmooth hwinters hw = lrgdp if date<tq(2002q2), forecast(40) parms(`best')
pnum sec4_3_gdp4_parms a r(alpha) b r(beta)
local T = r(N)
foreach h in 1 4 8 20 40 {
    pnum sec4_3_gdp4 h`h' hw[`T'+`h']
}

* 4.2  forecast-2b.do: seasonal Holt-Winters, 52 weeks
use "$ITSUS_DATA/currcomp", clear
generate lcc = log(currcomp)
generate wdate = wofd(date)
drop if wdate==wdate[_n-1]
tsset wdate, weekly
tssmooth shwinters shw = lcc, forecast(104) $tight
pnum sec4_2_shw_parms a r(alpha) b r(beta) g r(gamma)
pnum sec4_2_shw_state s1_0 r(s1_0) s2_0 r(s2_0) level r(constant) slope r(linear) rmse r(rmse)
local T = r(N)
pnum sec4_2_shw t1 shw[1] t2 shw[2] tT shw[`T']
foreach h in 1 26 52 104 {
    pnum sec4_2_shw h`h' shw[`T'+`h']
}
tssmooth shwinters backtest = lcc if wdate<=tw(2000w17), forecast(500)
tsspolish lcc if wdate<=tw(2000w17), method(shwinters) start(`r(alpha)' `r(beta)' `r(gamma)')
local best `r(parms)'
drop backtest
tssmooth shwinters backtest = lcc if wdate<=tw(2000w17), forecast(500) parms(`best')
pnum sec4_2_backtest_parms a r(alpha) b r(beta) g r(gamma)
local T = r(N)
foreach h in 1 100 250 500 {
    pnum sec4_2_backtest h`h' backtest[`T'+`h']
}

parity_close
