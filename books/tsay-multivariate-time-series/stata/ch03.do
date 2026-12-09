* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 3 -- cross-correlation matrices and the VAR fits of the chapter
* (rcommands_ch3.txt). VMA / VARMA models are not run (no StatsPAI counterpart).
clear all
do mts_setup.do
parity_open ch03

* 3.1 decile returns, lags 0-6
import delimited using "$csv/m-dec15678-6111.csv", clear asdouble
gen double d5 = ln(dec5+1)*100
gen double d8 = ln(dec8+1)*100
gen t = _n
tsset t
pxcorr ex3_1_ccm 6 d5 d8

* IBM and KO, lags 0-12
import delimited using "$csv/m-ibmko-0111.csv", clear asdouble
replace ibm = ln(ibm+1)*100
replace ko = ln(ko+1)*100
gen t = _n
tsset t
pxcorr ex3_1_ibmko 12 ibm ko

* 3.6 hog data
import delimited using "$csv/ushog.csv", clear asdouble
gen t = _n
tsset t
varsoc hogsup hogpri cornsup cornpri wages, maxlag(9)
pvarsoc ex3_4_hog_varsoc
pmtsorder ex3_4_hog_mts 5 82

* 3.15 PCE and DSPI growth
import delimited using "$csv/m-pce.csv", clear asdouble
tempfile pce
save `pce'
import delimited using "$csv/m-dspi.csv", clear asdouble
merge 1:1 year mon using `pce', nogenerate
sort year mon
gen t = _n
tsset t
gen double lpce = ln(pce)
gen double ldspi = ln(dspi)
gen double pceg = 100*D.lpce
gen double dspig = 100*D.ldspi
drop in 1
replace t = _n
tsset t
varsoc pceg dspig, maxlag(13)
pvarsoc ex3_5_pce_varsoc
pmtsorder ex3_5_pce_mts 2 638
var pceg dspig, lags(1/3) dfk
pvar ex3_5_pce_var pceg dspig
* refVAR(m1, thres=1): the book's zero
constraint define 1 [pceg]L2.pceg = 0
var pceg dspig, lags(1/3) constraints(1)
pvar ex3_6_pce_refvar pceg dspig
constraint drop _all

* 3.16 housing starts and mortgage rate
import delimited using "$csv/m-hsmort7112.csv", clear asdouble
gen t = _n
tsset t
gen double dhs = D.hs/1000
gen double dmort = D.mort
drop in 1
replace t = _n
tsset t
drop hs mort
rename (dhs dmort) (hs mort)
varsoc hs mort, maxlag(13)
pvarsoc ex3_8_hs_varsoc
pmtsorder ex3_8_hs_mts 2 491
var hs mort, lags(1/4) dfk
pvar ex3_8_hs_var hs mort
* refVAR(m1, thres=1): the book's four zeros
constraint define 1 [mort]_cons = 0
constraint define 2 [hs]L3.hs = 0
constraint define 3 [mort]L3.hs = 0
constraint define 4 [mort]L4.hs = 0
var hs mort, lags(1/4) constraints(1/4)
pvar ex3_9_hs_refvar hs mort
constraint drop _all

parity_close
