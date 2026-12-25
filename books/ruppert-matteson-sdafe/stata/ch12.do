* Ruppert & Matteson, SDAFE 2e, Chapter 12 (ch12.do).
clear all
do sd_setup.do
parity_open ch12

capture program drop plb
program define plb
    * plb <id> <var> <model df> <lags...>: Ljung-Box Q and p with lags - df degrees of freedom
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken df 0 : 0
    local out
    foreach k of local 0 {
        quietly wntestq `v', lags(`k')
        local out `out' Q`k' `=r(stat)' p`k' `=chi2tail(`k'-`df',r(stat))'
    }
    pnum `id' `out'
end

* Inflation
import delimited using "$csv/Mishkin.csv", clear asdouble case(preserve)
gen t = _n
tsset t
gen double y = pai1
gen double dy = D.y
plb ex12_1_lb dy 0 10
quietly arima y, ar(1) $tight
parima ex12_3_ar1
predict double res, residuals
plb ex12_3_lbres res 1 24
drop res
local out
forvalues p = 1/20 {
    quietly arima dy, ar(1/`p') $tight
    local out `out' ll`p' `=e(ll)'
}
pnum ex12_4_ar_ll `out'
quietly arima y, ar(1/7) $tight
parima ex12_4_ar7
local out
forvalues q = 1/9 {
    quietly arima dy, ma(1/`q') $tight
    local out `out' ll`q' `=e(ll)'
}
pnum ex12_4_ma_ll `out'
quietly arima dy, ma(1/2) $tight
parima ex12_5_ma2
predict double res2, residuals
quietly arima dy, ma(1/3) $tight
parima ex12_5_ma3
predict double res3, residuals
plb ex12_5_ma3_lb res3 3 5 10 15
plb ex12_5_ma2_lb res2 2 5 10 15
* unit roots, ARIMA(1,1,1)
quietly dfuller y, trend lags(7)
psc ex12_8_adf r(Zt)
quietly pperron y, trend lags(5)
psc ex12_8_pp r(Zrho)
quietly kpss y, notrend maxlag(5)
psc ex12_8_kpss r(kpss5)
quietly arima y, arima(1,1,1) noconstant $tight
parima ex12_8_arima111
* Box-Pierce on its residuals: n sum_{k<=15} r_k^2, 15 - 2 degrees of freedom
predict double r111, residuals
quietly corrgram r111, lags(15)
local bp = 0
forvalues k = 1/15 {
    local bp = `bp' + el(r(AC),1,`k')^2
}
quietly count if !missing(r111)
local bp = r(N)*`bp'
pnum ex12_8_bp Q15 `bp' p15 chi2tail(13,`bp')
* auto.arima(diff(y), max.p=20, max.q=0, d=0, ic="aic"/"bic") selects AR(8) / AR(6) with zero mean
quietly arima dy, ar(1/8) noconstant $tight
parima ex12_4_auto_aic
quietly estat ic
matrix S = r(S)
local aic8 = S[1,5]
quietly arima dy, ar(1/6) noconstant $tight
parima ex12_4_auto_bic
quietly estat ic
matrix S = r(S)
pnum ex12_4_auto_ic aic8 `aic8' bic6 S[1,6]
* 100-step forecasts of the changes from the MA(3)
quietly arima dy, ma(1/3) $tight
tsappend, add(100)
predict double f, y dynamic(492)
predict double mse, mse dynamic(492)
forvalues j = 1/100 {
    file write pfile "ex12_8_forecast,f`j'," %21.0g (f[491+`j']) "," %21.0g (sqrt(mse[491+`j'])) _n
}

* BMW
import delimited using "$csv/bmw.csv", clear asdouble case(preserve)
gen t = _n
tsset t
plb ex12_2_lb bmw 0 5
quietly arima bmw, ar(1) $tight
parima ex12_2_ar1
predict double res, residuals
plb ex12_2_lbres res 1 5 10 15 20

* risk-free rate
import delimited using "$csv/Capm.csv", clear asdouble case(preserve)
gen t = _n
tsset t
gen double drf = D.rf
quietly arima rf, arima(2,1,0) noconstant $tight
parima ex12_6_rf_ari
local out
forvalues p = 0/2 {
    forvalues q = 0/2 {
        if `p' + `q' == 0 continue
        local spec
        if `p' > 0 local spec `spec' ar(1/`p')
        if `q' > 0 local spec `spec' ma(1/`q')
        * arima's own start ends at a lower local maximum for ARMA(1,2) and
        * ARMA(2,2): arimams.ado also starts it from 20 random points
        arimams drf, spec(`spec') starts(20) fit($tight)
        local out `out' ll_p`p'_q`q' `=e(ll)'
    }
}
pnum ex12_6_rf_grid `out'
quietly arima drf, ar(1) ma(1) $tight
parima ex12_6_rf_arma11

* CPI and IP, 1977-1987
import delimited using "$csv/CPI_dat.csv", clear asdouble case(preserve)
keep in 769/900
gen t = _n
tsset t
gen double lcpi = ln(CPI)
gen double d2 = D2.lcpi
quietly arima d2, ma(1/2) $tight
parima ex12_7_cpi_ma2
predict double res, residuals
plb ex12_7_cpi_lb res 2 20
import delimited using "$csv/IP_dat.csv", clear asdouble case(preserve)
keep in 697/828
gen t = _n
tsset t
gen double lip = ln(IP)
gen double d1 = D.lip
quietly arima d1, ar(1) $tight
parima ex12_7_ip_ar1

* TbGdpPi
import delimited using "$csv/TbGdpPi.csv", clear asdouble case(preserve)
gen t = _n
tsset t
local out
foreach v in r y pi {
    quietly dfuller `v', trend lags(6)
    local a = r(Zt)
    gen double d`v' = D.`v'
    quietly dfuller d`v', trend lags(6)
    local out `out' lev_`v' `a' dif_`v' `=r(Zt)'
}
pnum ex12_9_adf `out'

parity_close
