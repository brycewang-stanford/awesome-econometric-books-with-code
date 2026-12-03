* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 6 --
* univariate models: bj-1.do, gdp-1.do, gdp-2.do, gdp-3.do, gdp-4.do.
* The simulated white noise of gdp-2.do is a NumPy draw written by
* ch06_univariate_models.py (run it first).
clear all
do bk_setup.do
parity_open ch06

* arima's default convergence criterion stops about 1e-4 (relative) short of
* the maximum of the likelihood; Newton-Raphson with tight tolerances reaches
* it (vce(opg) keeps the default standard errors).
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)

* ARIMA estimates in e(b) order: regressors, _cons, AR, MA, sigma (as "sig").
capture program drop parima
program define parima
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "sigma" local nm sig
        else if "`e'" == "ARMA" local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* 6.1  bj-1.do: qroots, a(0.85) b(-0.9) c(1)
local a = 0.85
local b = -0.9
local c = 1.0
local disc = (`b')^2 - 4*(`a')*(`c')
local temp = sqrt(abs(`disc'))/(2*(`a'))
local mb = -(`b')/(2*(`a'))
pnum sec6_1_qroots disc `disc' re `mb' im `temp' mod sqrt((`mb')^2+(`temp')^2)

* 6.2  gdp-1.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
regress lrgdp date
pex sec6_2_trend
psc sec6_2_growth 400 * _b[date]

* 6.3  gdp-2.do
import delimited using "$sim/gdp2.csv", clear asdouble
tsset t
generate ar1_9 = epsilon in f
replace ar1_9 = 0.9*L.ar1_9 + epsilon in 2/l
generate ar1_7 = epsilon in f
replace ar1_7 = 0.7*L.ar1_7 + epsilon in 2/l
generate ar2 = epsilon
replace ar2 = 0.9*L.ar2 - 0.1*L2.ar2 + epsilon in 3/l
generate ma1 = epsilon - 0.9*L.epsilon
generate ma2 = epsilon - 0.9*L.epsilon + 0.1*L2.epsilon
generate arma11 = epsilon in f
replace arma11 = 0.7*L.arma11 + epsilon - 0.5*L.epsilon in 2/l
foreach v in epsilon ar1_9 ar1_7 ar2 ma1 ma2 arma11 {
    quietly corrgram `v', lags(20)
    matrix AC = r(AC)
    matrix PAC = r(PAC)
    forvalues k = 1/20 {
        pnum sec6_3_`v' ac`k' AC[1,`k']
    }
    forvalues k = 1/20 {
        pnum sec6_3_`v' pac`k' PAC[1,`k']
    }
}

* 6.4  gdp-3.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
generate growth = lrgdp - L.lrgdp
arima growth, arima(1,0,2) $tight
parima sec6_4_arma12
estat ic
matrix S = r(S)
pnum sec6_4_arma12_ic ll S[1,3] aic S[1,5] bic S[1,6]
psc sec6_4_arma12_annual 400 * _b[growth:_cons]
local psi11 = _b[ARMA:L.ar] + _b[ARMA:L.ma]
local psi12 = (_b[ARMA:L.ar])*(`psi11') + _b[ARMA:L2.ma]
local psi13 = (_b[ARMA:L.ar])*(`psi12')
local psi14 = (_b[ARMA:L.ar])*(`psi13')
arima growth, arima(1,0,1) $tight
parima sec6_4_arma11
estat ic
matrix S = r(S)
pnum sec6_4_arma11_ic ll S[1,3] aic S[1,5] bic S[1,6]
local psi21 = _b[ARMA:L.ar] + _b[ARMA:L.ma]
local psi22 = (_b[ARMA:L.ar])*(`psi21')
local psi23 = (_b[ARMA:L.ar])*(`psi22')
local psi24 = (_b[ARMA:L.ar])*(`psi23')
pnum sec6_4_psi m1_1 `psi11' m1_2 `psi12' m1_3 `psi13' m1_4 `psi14'
pnum sec6_4_psi m2_1 `psi21' m2_2 `psi22' m2_3 `psi23' m2_4 `psi24'
arima growth, ar(1) $tight
parima sec6_4_ar1
arima growth, ma(1 2) $tight
parima sec6_4_ma2
arima growth, ar(1 2) $tight
parima sec6_4_ar2
arima growth, ma(1 2 3) $tight
parima sec6_4_ma3
arima growth, ma(1 2) $tight
predict resid, residual
wntestq resid
pnum sec6_4_wntestq Q r(stat) p r(p)
wntestb resid
pnum sec6_4_wntestb stat r(stat) p r(p)

arima growth, ar(1) $tight
predict arxb
predict arst, structural
predict ardy, dynamic(tq(2008q1))
predict art0, t0(tq(2008q1))
arima growth, ma(1 2) $tight
predict maxb
predict mady, dynamic(tq(2008q1))
foreach x in arxb arst ardy art0 maxb mady {
    replace `x' = 400 * `x'
    local j = 0
    forvalues i = 1/`=_N' {
        if date[`i'] > tq(2006q4) & !missing(`x'[`i']) {
            local ++j
            pnum sec6_4_`x' p`j' `x'[`i']
        }
    }
}

* 6.5  gdp-4.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lrgdp = log(gdp2005)
generate growth = 400*D.lrgdp
regress lrgdp date if date<tq(2002q2)
pex sec6_5_trend
arima growth if date<tq(2002q2), ar(1) $tight
parima sec6_5_ar1
predict ardg, dynamic(tq(2002q2))
arima growth if date<tq(2002q2), ma(1 2) $tight
parima sec6_5_ma2
predict madg, dynamic(tq(2002q2))
forvalues i = 1/`=_N' {
    if date[`i'] >= tq(2002q2) & !missing(growth[`i']) {
        local h = date[`i'] - tq(2002q2) + 1
        pnum sec6_5_ardg h`h' ardg[`i']
        pnum sec6_5_madg h`h' madg[`i']
    }
}
arima lrgdp date, arima(1,0,2) $tight
parima sec6_5_levels
tempfile temp
save `temp'
use "$ITSUS_DATA/monthly", clear
generate paych = 400 * (payroll - payroll[_n-3])/payroll[_n-3]
generate year = year(dofm(date))
generate quarter = quarter(dofm(date))
generate qdate = yq(year,quarter)
keep if !mod(month(dofm(date)),3)
keep qdate paych
rename qdate date
tsset date, quarterly
merge 1:1 date using `temp'
arima growth paych if date<tq(2002q2), ar(1) $tight
parima sec6_5_armax
predict armax, dynamic(tq(2002q2))
forvalues i = 1/`=_N' {
    if date[`i'] >= tq(2002q2) & !missing(growth[`i']) & !missing(paych[`i']) {
        local h = date[`i'] - tq(2002q2) + 1
        pnum sec6_5_armax_dyn h`h' armax[`i']
    }
}

parity_close
