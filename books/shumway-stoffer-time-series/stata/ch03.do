* Shumway and Stoffer (5e), Chapter 3 -- ARIMA models (ch03.do).
* Example 3.7's draw is written by ch03_arima.py (run it first).
* arima: Newton-Raphson with tight tolerances ($tight), OPG standard errors.
clear all
do ss_setup.do
parity_open ch03

* Example 3.7 -- parameter redundancy
import delimited using "$sim/ex3_7.csv", clear asdouble
generate t = _n
tsset t
arima x, arima(1,0,1) $tight
parima ex3_7

* Example 3.17 -- Recruitment ACF/PACF and AR(2) by OLS
ssload soirec
pacf ex3_17_acf rec 48 yw
regress rec L.rec L2.rec
pex ex3_17

* Example 3.27 -- Yule-Walker AR(2) (sp.ar_yw): ar.yw's var.pred = c0 prod(1 - pacf^2) n/(n-p-1)
quietly corrgram rec, lags(2)
matrix AC = r(AC)
matrix PAC = r(PAC)
quietly summarize rec
scalar n = r(N)
scalar xbar = r(mean)
scalar c0 = r(Var) * (n - 1) / n
mata:
    r = st_matrix("AC")
    R = (1, r[1] \ r[1], 1)
    phi = lusolve(R, r')
    c0 = st_numscalar("c0"); n = st_numscalar("n")
    pyw = st_matrix("PAC")
    vp = c0 * (1 - phi[2]^2) * (1 - r[1]^2) * n / (n - 3)
    V = luinv(R * c0) * vp / n
    st_numscalar("vp", vp)
    st_matrix("phi", phi')
    st_matrix("Vyw", V)
end
forvalues j = 1/2 {
    file write pfile "ex3_27,ar`j'," %21.0g (phi[1,`j']) "," %21.0g (sqrt(Vyw[`j',`j'])) _n
}
pnum ex3_27_var mean xbar var_pred vp

* Example 3.30 -- AR(2) by maximum likelihood
arima rec, ar(1/2) $tight
parima ex3_30

* Examples 3.8, 3.11, 3.12, 3.15 and 3.43 -- psi- and pi-weights, ACF and PACF
* of given ARMA models: arima with the coefficients fixed by constraints, then
* irf (parmaw.ado)
parmaw ex3_8_psi, ar(.9) ma(.5) lags(10) what(psi)
parmaw ex3_8_pi, ar(.9) ma(.5) lags(10) what(pi)
parmaw ex3_8_rw, ar(1) lags(20) what(psi)
parmaw ex3_11_psi, ar(.9) ma(.5) lags(50) what(psi)
parmaw ex3_12_psi, ar(1.5 -.75) lags(50) what(psi)
mata:
    z = polyroots((1, -1.5, .75))
    z1 = select(z, Im(z) :> 0)
    a = arg(z1)
    st_numscalar("z_re", Re(z1)); st_numscalar("z_im", Im(z1)); st_numscalar("z_arg", a)
end
pnum ex3_12_root re scalar(z_re) im scalar(z_im) arg scalar(z_arg) period 2*_pi/scalar(z_arg)
parmaw ex3_15_acf, ar(1.5 -.75) lags(24) what(acf) steps(1000)
* beyond lag 2 the PACF of an AR(2) is zero (rounding noise on both sides)
parmaw ex3_15_pacf, ar(1.5 -.75) lags(2) what(pacf) steps(1000)
parmaw ex3_43_acf, ar(0 0 0 0 0 0 0 0 0 0 0 .8) ma(-.5) lags(50) what(acf) steps(4000)
* the PACF is below 4e-8 after lag 36, where rounding (6e-16) dominates
parmaw ex3_43_pacf, ar(0 0 0 0 0 0 0 0 0 0 0 .8) ma(-.5) lags(36) what(pacf) steps(4000)

* Example 3.38 -- EWMA (HoltWinters): level starts at x1, alpha by the one-step sum of squares
import delimited using "$sim/ex3_38.csv", clear asdouble
generate t = _n
tsset t
tssmooth exponential double s = x, s0(`=x[1]')
pnum ex3_38 a r(alpha)

* Example 3.32 -- conditional least squares (the book's Gauss-Newton) for an MA(1)
ssload varve
generate double lv = ln(varve)
generate double dlv = D.lv
keep if !missing(dlv)
replace t = _n
tsset t
arima dlv, ma(1) noconstant condition technique(nr) nrtolerance(1e-10) tolerance(1e-12) iterate(300)
pnum ex3_32_css theta _b[ARMA:L.ma]

* Example 3.39 -- IMA(1,1) with drift and ARIMA(1,1,1) for log varve
ssload varve
generate double lv = log(varve)
arima D.lv, ma(1) $tight
parima ex3_39_ima
* as in Example 3.45, start Newton-Raphson at the default optimizer's
* (invertible) solution; from arima's own start it finds theta = -1/0.886
quietly arima D.lv, ar(1) ma(1) noconstant
matrix b0 = e(b)
arima D.lv, ar(1) ma(1) noconstant from(b0, copy) $tight
parima ex3_39_arima

* Example 3.40 -- mortality regression with AR(2) errors
ssload mort
generate double trend = time
quietly summarize tempr
generate double temp = tempr - r(mean)
generate double temp2 = temp^2
regress cmort trend temp temp2 part
predict double u, residuals
pacf ex3_40_acf u 52 yw
arima cmort trend temp temp2 part, ar(1/2) $tight
parima ex3_40

* Example 3.41 -- lynx regression with AR(2) errors
ssload lynx
generate double L = Lynx
generate double L1 = L.Lynx
generate double LH1 = L.Lynx * L.Hare
drop if missing(L1)
replace t = _n
tsset t
regress L L1 LH1
predict double u, residuals
pacf ex3_41_acf u 20 yw
arima L L1 LH1, ar(1/2) $tight
parima ex3_41

* Example 3.45 -- seasonal ARIMA for carbon dioxide, 60-month forecasts
ssload cardox
preserve
generate double dd = DS12.cardox
keep if !missing(dd)
tsset t
pacf ex3_45_acf dd 38 yw
restore
* Newton-Raphson from arima's own starting values walks to the
* noninvertible seasonal MA root (about 1/0.87); start it from the default
* optimizer's (invertible) solution instead.
quietly arima cardox, arima(0,1,1) sarima(0,1,1,12) noconstant
matrix b0 = e(b)
arima cardox, arima(0,1,1) sarima(0,1,1,12) noconstant from(b0, copy) $tight
parima ex3_45_ima
quietly arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant
matrix b0 = e(b)
arima cardox, arima(1,1,1) sarima(0,1,1,12) noconstant from(b0, copy) $tight
parima ex3_45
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
    a = J(1, 15, 0); a[1] = 1; a[2] = -st_numscalar("ar1")
    d = J(1, 15, 0); d[1] = 1; d[2] = -1
    a = Re(polymult(polymult(a[1..2], (1, -1)), (1, J(1, 11, 0), -1)))
    m = Re(polymult((1, st_numscalar("ma1")), (1, J(1, 11, 0), st_numscalar("sma"))))
    m = m, J(1, H, 0)
    a = a, J(1, H, 0)
    psi = J(1, H, 0); psi[1] = 1
    for (j = 2; j <= H; j++) {
        s = m[j]
        for (i = 2; i <= j; i++) s = s - a[i] * psi[j - i + 1]
        psi[j] = s
    }
    st_matrix("se45", st_numscalar("sig") * sqrt(runningsum(psi :^ 2)))
end
forvalues h = 1/60 {
    file write pfile "ex3_45_fcast,h`h'," %21.0g (f[`n'+`h']) "," %21.0g (se45[1,`h']) _n
}

parity_close
