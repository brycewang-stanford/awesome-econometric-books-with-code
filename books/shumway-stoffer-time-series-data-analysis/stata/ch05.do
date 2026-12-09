* Shumway and Stoffer, Time Series: A Data Analysis Approach Using R (2nd ed.),
* Chapter 5 -- ARIMA models (ch05.do). The simulated series are written by
* ch05_arima.py (run it first). arima: Newton-Raphson with tight tolerances
* ($tight), OPG standard errors.
clear all
do tsda_setup.do
parity_open ch05

capture program drop pbookic
program define pbookic
    * sarima's AIC, AICc and BIC: R's AIC/BIC over n; R's k counts sigma^2
    args id
    local n = e(N)
    local k = e(k)
    local kk = `k' - 1
    local aic = (-2*e(ll) + 2*`k')/`n'
    pnum `id' aic `aic' aicc (`n'*`aic'+(2*`kk'^2+2*`kk')/(`n'-`kk'-1))/`n' bic (-2*e(ll)+log(`n')*`k')/`n'
end

* Examples 5.2 and 5.9 -- log varve
tsload varve
generate double lv = ln(varve)
generate double dlv = D.lv
arima dlv, ma(1) noconstant $tight
parima ex5_2_diff
arima lv, arima(0,1,1) noconstant $tight
parima ex5_2
parima ex5_9_ima
* as in the 5th-edition port, start Newton-Raphson at the default
* optimizer's (invertible) solution
quietly arima lv, arima(1,1,1) noconstant
matrix b0 = e(b)
arima lv, arima(1,1,1) noconstant from(b0, copy) $tight
parima ex5_9_arima

* Example 5.4 -- ARIMA(1,1,0) with drift and 50 forecasts
simload ex5_4
arima y, arima(1,1,0) $tight
parima ex5_4
scalar phi = _b[ARMA:L.ar]
scalar sig = _b[sigma:_cons]
local n = _N
tsappend, add(50)
predict double f, y dynamic(`=`n'+1')
* psi-weights of (1 - phi B)(1 - B): psi_j = (1 + phi) psi_(j-1) - phi psi_(j-2)
mata:
    H = 50
    phi = st_numscalar("phi")
    psi = J(1, H, 0); psi[1] = 1; psi[2] = 1 + phi
    for (j = 3; j <= H; j++) psi[j] = (1 + phi) * psi[j - 1] - phi * psi[j - 2]
    st_matrix("se54", st_numscalar("sig") * sqrt(runningsum(psi :^ 2)))
end
forvalues h = 1/50 {
    file write pfile "ex5_4_fcast,h`h'," %21.0g (f[`n'+`h']) "," %21.0g (se54[1,`h']) _n
}

* Examples 5.3, 5.4, 5.6, 5.11 and 5.12 -- psi-weights, ACF and PACF of given
* models: arima with the coefficients fixed by constraints, then irf (parmaw.ado)
parmaw ex5_3_psi, ar(1) lags(20) what(psi)
parmaw ex5_4_psi, ar(1.9 -.9) lags(60) what(psi)
parmaw ex5_6_psi, ar(.35) lags(10) what(psi)
parmaw ex5_11_acf, ar(0 0 0 0 0 0 0 0 0 0 0 .95) lags(100) what(acf) steps(8000)
* the PACF is zero beyond lag 12; past lag 23 those zeros are rounding noise
parmaw ex5_11_pacf, ar(0 0 0 0 0 0 0 0 0 0 0 .95) lags(23) what(pacf) steps(8000)
parmaw ex5_12_model_acf, ar(0 0 0 0 0 0 0 0 0 0 0 .8) ma(-.5) lags(50) what(acf) steps(4000)
* the PACF is below 4e-8 after lag 36, where rounding (6e-16) dominates
parmaw ex5_12_model_pacf, ar(0 0 0 0 0 0 0 0 0 0 0 .8) ma(-.5) lags(36) what(pacf) steps(4000)

* Example 5.5 -- EWMA: level starts at x1, alpha by the one-step sum of squares
simload ex5_5
tssmooth exponential s = x, s0(`=x[1]')
pnum ex5_5 a r(alpha)

* Examples 5.6-5.8 -- GNP growth
tsload gnp
pacf ex5_6_acf gnp 48
generate double lg = ln(gnp)
generate double g = D.lg
keep if !missing(g)
replace t = _n
tsset t
pacf ex5_6_acf_growth g 25 yw
arima g, ma(1/2) $tight
parima ex5_6_ma2
pbookic ex5_8_ma2
arima g, ar(1) $tight
parima ex5_6_ar1
pbookic ex5_8_ar1
arima g, ma(1/3) $tight
parima ex5_7_ma3
arima g, ar(1/2) $tight
parima ex5_7_ar2

* Example 5.10 -- degree-10 polynomial for the U.S. population: fitted values
tsload USpop20
generate double tt = time - 1960
forvalues k = 1/10 {
    generate double t`k' = tt^`k'
}
regress USpop20 t1-t10
predict double fit, xb
forvalues i = 1/`=_N' {
    file write pfile "ex5_10,fit`i'," %21.0g (fit[`i']) ",0" _n
}

* Example 5.12 -- differenced birth series
tsload birth
generate double d = D.birth
keep if !missing(d)
replace t = _n
tsset t
pacf ex5_12_acf d 48 yw

* Example 5.15 -- carbon dioxide
tsload cardox
generate double dd = D.S12.cardox
preserve
keep if !missing(dd)
replace t = _n
tsset t
pacf ex5_15_acf dd 48 yw
restore
quietly arima cardox, arima(0,1,1) sarima(0,1,1,12) noconstant
matrix b0 = e(b)
arima cardox, arima(0,1,1) sarima(0,1,1,12) noconstant from(b0, copy) $tight
parima ex5_15_ima
quietly arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant
matrix b0 = e(b)
arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant from(b0, copy) $tight
parima ex5_15
scalar ar1 = _b[ARMA:L.ar]
scalar ma1 = _b[ARMA:L.ma]
scalar sma = _b[ARMA12:L.ma]
scalar sig = _b[sigma:_cons]
local n = _N
tsappend, add(60)
predict double f, y dynamic(`=`n'+1')
* psi-weights of (1 - ar1 B)(1 - B)(1 - B^12) x = (1 + ma1 B)(1 + sma B^12) e
mata:
    H = 60
    a = Re(polymult(polymult((1, -st_numscalar("ar1")), (1, -1)), (1, J(1, 11, 0), -1)))
    m = Re(polymult((1, st_numscalar("ma1")), (1, J(1, 11, 0), st_numscalar("sma"))))
    m = m, J(1, H, 0)
    a = a, J(1, H, 0)
    psi = J(1, H, 0); psi[1] = 1
    for (j = 2; j <= H; j++) {
        s = m[j]
        for (i = 2; i <= j; i++) s = s - a[i] * psi[j - i + 1]
        psi[j] = s
    }
    st_matrix("se515", st_numscalar("sig") * sqrt(runningsum(psi :^ 2)))
end
forvalues h = 1/60 {
    file write pfile "ex5_15_fcast,h`h'," %21.0g (f[`n'+`h']) "," %21.0g (se515[1,`h']) _n
}

* Example 5.16 -- lynx regression and AR(2) errors
tsload lynx
generate double L1 = L.Lynx
generate double LH1 = L.Lynx * L.Hare
keep if !missing(L1)
replace t = _n
tsset t
regress Lynx L1 LH1
pex ex5_16_ols
predict double u, residuals
pacf ex5_16_acf u 20 yw
arima Lynx L1 LH1, ar(1/2) $tight
parima ex5_16

parity_close
