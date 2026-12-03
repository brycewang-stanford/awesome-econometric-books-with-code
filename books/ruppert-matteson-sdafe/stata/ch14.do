* Ruppert & Matteson, SDAFE 2e, Chapter 14 (ch14.do).
clear all
do sd_setup.do
parity_open ch14

import delimited using "$csv/bmw.csv", clear asdouble case(preserve)
gen t = _n
tsset t
quietly arch bmw, ar(1) arch(1) garch(1) $tight
parch ex14_1_bmw_norm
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

parity_close
