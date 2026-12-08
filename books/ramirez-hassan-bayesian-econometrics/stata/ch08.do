* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 8 (ch08.do).
clear all
do bh_setup.do
parity_open ch08
local arimaopt technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(100)

* 8.1 interest rate on inflation and deficit, first differences
import delimited using "$app/16INTDEF.csv", clear asdouble case(preserve)
tsset Year
gen double di3 = D.i3
gen double dinf = D.inf
gen double ddef = D.def
regress di3 dinf ddef
pex ex8_1_ols

* 8.2 regression with AR(1) errors (ML)
arima di3 dinf ddef, ar(1) `arimaopt'
pex ex8_2_reg, eq(di3)
pex ex8_2_reg_ar, eq(ARMA)
pnum ex8_2_reg_sigma sigma_e [sigma]_b[_cons]

* 8.2 simulated AR(2)
import delimited using "$sim/ar2.csv", clear asdouble
tsset t
arima y, ar(1/2) `arimaopt'
pex ex8_2_ar2, eq(y)
tempname b V
file write pfile "ex8_2_ar2,L.ar," %21.0g ([ARMA]_b[L.ar]) "," %21.0g ([ARMA]_se[L.ar]) _n
file write pfile "ex8_2_ar2,L2.ar," %21.0g ([ARMA]_b[L2.ar]) "," %21.0g ([ARMA]_se[L2.ar]) _n
pnum ex8_2_ar2_sigma sigma_e [sigma]_b[_cons]

* 8.4 VAR(1) on the differenced fiscal data, last four quarters held back
import delimited using "$app/18USAfiscal.csv", clear asdouble case(preserve)
gen t = _n
tsset t
gen double dttr = D.ttr
gen double dgs = D.gs
gen double dgdp = D.gdp
var dttr dgs dgdp if t <= 302, lags(1)
pex ex8_4_ttr, eq(dttr)
pex ex8_4_gs, eq(dgs)
pex ex8_4_gdp, eq(dgdp)

parity_close
