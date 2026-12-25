* Tsay, An Introduction to Analysis of Financial Data with R, Chapter 5 (ch05.do).
clear all
do ts_setup.do
do tsml.do
parity_open ch05

* 5.2 time-varying correlation of CSCO and CAT from GARCH(1,1) volatilities
import delimited using "$csv/d-c2c-0110.csv", clear asdouble
replace csco = ln(csco+1)
replace cat = ln(cat+1)
gen double xp = csco + cat
gen double xm = csco - cat
gen t = _n
tsset t
foreach v in csco cat xp xm {
    tsfine arch `v', arch(1) garch(1) $tight
    parch sec5_2_`v'
    predict double h_`v', variance
}
gen double cor = (h_xp - h_xm)/4/sqrt(h_cat*h_csco)
quietly summarize cor
pnum sec5_2_cor mean r(mean) min r(min) max r(max) first cor[1] last cor[_N]

* 5.3 time-varying beta of CAT against the S&P 500
keep t cat
tempfile c
save `c'
import delimited using "$csv/d-sp500-0110.csv", clear asdouble
rename v1 sp5
gen t = _n
merge 1:1 t using `c', nogenerate
tsset t
gen double xp = cat + sp5
gen double xm = cat - sp5
foreach v in xp xm sp5 {
    arch `v', arch(1) garch(1) $tight
    parch sec5_3_`v'
    predict double h_`v', variance
}
gen double beta = (h_xp - h_xm)/(4*h_sp5)
quietly summarize beta
gen idx = t if beta == r(max)
quietly summarize idx
local am = r(mean)
quietly summarize beta
pnum sec5_3_beta mean r(mean) min r(min) max r(max) argmax `am'
regress cat sp5
pex sec5_3_capm

* 5.4 weekly US regular gasoline price
import delimited using "$csv/w-petroprice.csv", clear asdouble
gen double cprice = us - us[_n-1]
drop in 1
gen t = _n
tsset t
arima cprice, ar(1/3) sarima(2,0,0,5) $tight
parima sec5_4_sar
arima cprice, ar(1/3) sarima(2,0,0,5) noconstant $tight
parima sec5_4_sar_nomean
arima cprice, sarima(2,0,0,5) noconstant $tight
parima sec5_4_sar_only

* AR(3)-GARCH(1,1) of the seasonally adjusted changes
gen double adjcp = cprice - 0.0983*cprice[_n-5] - 0.1152*cprice[_n-10]
keep if t >= 11 & t <= 716
replace t = _n
tsset t
arch adjcp, ar(1/3) arch(1) garch(1) noconstant $tight
parch sec5_4_ar3_garch
arch adjcp, ar(1/3) arch(1) garch(1) noconstant distribution(t) $tight
parch sec5_4_ar3_garch_t

* AR(1)-GARCH(1,1) with skewed t errors (fGarch sstd): no Stata command, the
* likelihood in Mata, positive variances only; start values as fGarch's
quietly summarize adjcp
local v0 = 0.1*r(Var)
tsml_fit ar1sstd adjcp "0.1 `v0' 0.1 0.8 4 1" "ar1 omega alpha1 beta1 nu skew"
pex sec5_4_ar1_garch_sstd

* back-test of the AR(3) model: origin 650, horizons 1 and 2
local T = _N
local s1 = 0
local s2 = 0
local a1 = 0
local a2 = 0
local n2 = 0
forvalues n = 650/`=`T'-1' {
    quietly arima adjcp if t <= `n', ar(1/3) noconstant $tight
    capture drop fh
    quietly predict double fh, dynamic(`=`n'+1')
    local e = adjcp[`n'+1] - fh[`n'+1]
    local s1 = `s1' + (`e')^2
    local a1 = `a1' + abs(`e')
    if `n' + 2 <= `T' {
        local e = adjcp[`n'+2] - fh[`n'+2]
        local s2 = `s2' + (`e')^2
        local a2 = `a2' + abs(`e')
        local n2 = `n2' + 1
    }
}
local n1 = `T' - 650
pnum sec5_4_backtest rmse1 sqrt(`s1'/`n1') rmse2 sqrt(`s2'/`n2') mae1 `a1'/`n1' mae2 `a2'/`n2'

* back-test of the AR(1)-GARCH(1,1) skew-t model: origin 650, horizons 1 and 2;
* the forecasts are phi y(n) and phi^2 y(n)
local s1 = 0
local s2 = 0
local a1 = 0
local a2 = 0
local n2 = 0
forvalues n = 650/`=`T'-1' {
    quietly summarize adjcp if t <= `n'
    local v0 = 0.1*r(Var)
    quietly tsml_fit ar1sstd adjcp "0.1 `v0' 0.1 0.8 4 1" "ar1 omega alpha1 beta1 nu skew" if t <= `n'
    local phi = _b[ar1]
    local e = adjcp[`n'+1] - `phi'*adjcp[`n']
    local s1 = `s1' + (`e')^2
    local a1 = `a1' + abs(`e')
    if `n' + 2 <= `T' {
        local e = adjcp[`n'+2] - `phi'^2*adjcp[`n']
        local s2 = `s2' + (`e')^2
        local a2 = `a2' + abs(`e')
        local n2 = `n2' + 1
    }
}
pnum sec5_4_backtest_sstd rmse1 sqrt(`s1'/`n1') rmse2 sqrt(`s2'/`n2') mae1 `a1'/`n1' mae2 `a2'/`n2'

parity_close
