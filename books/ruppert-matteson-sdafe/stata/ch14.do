* Ruppert & Matteson, SDAFE 2e, Chapter 14 (ch14.do).
clear all
do sd_setup.do
parity_open ch14

import delimited using "$csv/bmw.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arch bmw, ar(1) arch(1) garch(1) $tight
parch ex14_1_bmw_norm
* fitdistr(e, "t") of the standardized residuals: location-scale t by ML
predict double eres, residuals
predict double hvar, variance
gen double z = eres/sqrt(hvar)
quietly mlexp (lngamma(({df}+1)/2) - lngamma({df}/2) - 0.5*ln(_pi*{df}) - ln({s}) ///
    - ({df}+1)/2*ln(1 + ((z - {m})/{s})^2/{df})), from(m=0 s=.7 df=4) ///
    technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14)
foreach p in m s df {
    file write pfile "ex14_1_bmw_fitdistr,`p'," %21.0g (_b[`p':_cons]) "," %21.0g (_se[`p':_cons]) _n
}
file write pfile "ex14_1_bmw_fitdistr,_N," %21.0g (e(N)) "," _n
quietly arch bmw, ar(1) arch(1) garch(1) distribution(t) $tight
parch ex14_1_bmw_t

import delimited using "$csv/nelsonplosser.csv", clear asdouble case(preserve)
egen nmiss = rowmiss(_all)
keep if nmiss == 0
gen double dlsp = ln(sp) - ln(sp[_n-1])
gen double dlip = ln(ip) - ln(ip[_n-1])
gen double dbnd = bnd - bnd[_n-1]
drop in 1
gen t = _n
tsset t
quietly regress dlsp dlip dbnd
pex ex14_2_np_lm
* auto.arima(resid.lm1) selects MA(1) with zero mean
predict double rlm, residuals
quietly arima rlm, ma(1) noconstant $tight
parima ex14_2_np_auto
quietly arima dlsp dlip dbnd, ma(1) $tight
parima ex14_2_np_ma1

import delimited using "$csv/TbGdpPi.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arch r, ar(1) arch(1) garch(1) $tight
parch ex14_3_tbill

import delimited using "$csv/GPRO.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arch V1, archm archmexp(sqrt(X)) arch(1) garch(1) $tight
parch ex14_4_gpro

import delimited using "$csv/SP500.csv", clear asdouble case(preserve)
keep in 1299/1804
gen t = _n
tsset t
quietly arch r500, ar(1) arch(1) garch(1) distribution(t) $tight
parch ex14_5_sp500

import delimited using "$csv/Irates.csv", clear asdouble case(preserve)
gen double lr = ln(r2)
gen double diffr = lr - lr[_n-1]
drop in 1
gen t = _n
tsset t
quietly arch diffr, ar(1) arch(1) garch(1) distribution(t) $tight
parch ex14_6_irates

* Multivariate Ljung-Box test of IBM and CRSP daily returns, in percent
import delimited using "$csv/CRSPday.csv", clear asdouble case(preserve)
gen double ibm100 = 100*ibm
gen double crsp100 = 100*crsp
pmq ex14_7_mq 5 ibm100 crsp100

parity_close
