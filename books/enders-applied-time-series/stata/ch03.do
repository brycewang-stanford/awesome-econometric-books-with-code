* Enders, Applied Econometric Time Series (4th ed.), Chapter 3 (ch03.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch03

* page 134: the price of oil
import delimited using "$csv/oil.csv", clear asdouble
gen t = _n
tsset t
gen double rate = 100*(ln(spot) - ln(L.spot))
pdescr sec3_134_stats rate
arima rate if t >= 5, ar(1 3) $tight
parll sec3_134_ar13
arima rate if t >= 5, ar(1) ma(3) $tight
parll sec3_134_ar1_ma3
arima rate if t >= 5, ma(1 3) $tight
parll sec3_134_ma13
predict double e if e(sample), residuals
plb sec3_134_ma13_q e 2 4 8
parchlm sec3_134_archlm e 4

* pages 135-136: real GDP growth
import delimited using "$csv/real.csv", clear asdouble
gen t = _n
tsset t
gen double dly = ln(rgdp) - ln(L.rgdp)
regress dly L.dly
pex sec3_135_ar1
predict double e if e(sample), residuals
parchlm sec3_135_archlm e 4

* pages 136-141: the spread
import delimited using "$csv/quarterly.csv", clear asdouble
gen t = _n
tsset t
gen double y = r5 - tbill
arima y, ar(1 2) ma(1 7) $tight
parll sec3_136_arma
predict double e if e(sample), residuals
gen double e2 = e^2
plb sec3_136_q e 4 4 8 12
plb sec3_136_q2 e2 0 4 8 12
parchlm sec3_136_archlm e 7

* pages 158-165: NYSE US 100
import delimited using "$csv/nyse_returns.csv", clear asdouble
gen t = _n
tsset t
pdescr sec3_158_stats rate
quietly corrgram rate, lags(25)
matrix A = r(AC)
forvalues j = 1/25 {
    pnum sec3_158_acf ac`j' A[1,`j']
}
plb sec3_158_acf_q rate 0 5 10 15 20 25
arima rate if t >= 4, ma(1) $tight
parll sec3_158_ma1
arima rate if t >= 4, ma(1/2) $tight
parll sec3_158_ma2
arima rate if t >= 4, ar(1) $tight
parll sec3_158_ar1
arima rate if t >= 4, ar(1/2) $tight
parll sec3_158_ar2
arima rate, ar(1/2) $tight
parll sec3_158_ar2_full
predict double e if e(sample), residuals
plb sec3_158_ar2_full_q e 2 5 10 15 20 25
parchlm sec3_158_archlm5 e 5
parchlm sec3_158_archlm1 e 1
arch rate, ar(1/2) arch(1) garch(1) $tight
parchll sec3_158_garch
arch rate, ar(1/2) arch(1) garch(1) distribution(t) $tight
parchll sec3_158_garch_t
arch rate, ar(1/2) arch(1) tarch(1) garch(1) distribution(t) $tight
pgjr sec3_158_tarch_t
arch rate, ar(1/2) earch(1) egarch(1) distribution(t) technique(bhhh 20 nr 200) difficult nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(300) vce(oim)
parchll sec3_158_egarch_t
arch rate, ar(1/2) arch(1/12) $tight
parchll sec3_158_arch12

* pages 169-171: daily exchange rates
import delimited using "$csv/exrates_daily.csv", clear asdouble
gen t = _n
tsset t
replace sw = 1/sw
foreach c in euro pound sw {
    local nm = cond("`c'" == "sw", "franc", "`c'")
    gen double d`c' = ln(`c') - ln(L.`c')
    quietly summarize d`c'
    gen double e`c' = d`c' - r(mean)
    plb sec3_169_`nm'_q e`c' 0 4 8 12
    parchlm sec3_169_`nm'_archlm e`c' 5
    arch d`c', arch(1) garch(1) $tight
    parchll sec3_169_`nm'_garch
}

parity_close
