* Pfaff, Chapter 1 (listings 1-1 to 1-4): correlogram, AR(2), ARMA models
* of US unemployment and forecasts. The simulated series are NumPy draws
* written by ch01_univariate_stationary.py (run it first).
clear all
do pf_setup.do
parity_open ch01

* 1.1 simulated AR(1)
import delimited using "$sim/ch01_ar1.csv", clear asdouble
generate t = _n
tsset t
corrgram y, lags(20)
matrix A = r(AC)
matrix P = r(PAC)
matrix Q = r(Q)
forvalues k = 1/20 {
    pnum ex1_1_acf ac`k' A[1,`k']
}
forvalues k = 1/20 {
    pnum ex1_1_acf pac`k' P[1,`k']
}
forvalues k = 1/20 {
    pnum ex1_1_acf Q`k' Q[1,`k']
}

* 1.2 simulated AR(2), no mean
import delimited using "$sim/ch01_ar2.csv", clear asdouble
generate t = _n
tsset t
arima y, ar(1/2) noconstant vce(oim) $tight
pall ex1_2_ar2

* 1.3 US unemployment 1890-1988
import delimited using "$csv/npext.csv", clear asdouble
keep if !missing(unemploy)
rename unemploy y
tsset year
foreach m in "arma20 ar(1/2)" "arma30 ar(1/3)" "arma11 arima(1,0,1)" {
    gettoken name spec : m
    arima y, `spec' vce(oim) $tight
    pall ex1_3_`name'
    estat ic
    matrix S = r(S)
    pnum ex1_3_`name'_ic ll e(ll) aic S[1,5]
    local ll_`name' = e(ll)
    if "`name'" != "arma30" {
        predict double e_`name', residuals
        wntestq e_`name', lags(20)
        local Q = r(stat)
        local pQ = r(p)
        swilk e_`name'
        pnum ex1_3_`name'_diag Q `Q' pQ `pQ' W r(W)
    }
}
local lr = 2*(`ll_arma30' - `ll_arma20')
pnum ex1_3_lrtest chi2 `lr' p chi2tail(1,`lr')

forvalues p = 0/3 {
    forvalues q = 0/3 {
        if `p' == 0 & `q' == 0 quietly arima y, $tight
        else if `q' == 0 quietly arima y, ar(1/`p') $tight
        else if `p' == 0 quietly arima y, ma(1/`q') $tight
        else quietly arima y, ar(1/`p') ma(1/`q') $tight
        quietly estat ic
        matrix S = r(S)
        if `p' == 3 & `q' == 2 psc ex1_3_aic_p3q2 S[1,5]
        else pnum ex1_3_aic_grid p`p'q`q' S[1,5]
    }
}

* 1.4 forecasts of the ARMA(1,1)
arima y, arima(1,0,1) vce(oim) $tight
tsappend, add(10)
predict double f, y dynamic(1989)
predict double fmse, mse dynamic(1989)
forvalues h = 1/10 {
    local i = 99 + `h'
    file write pfile "ex1_4_fc,h`h'," %21.0g (f[`i']) "," %21.0g (sqrt(fmse[`i'])) _n
}

parity_close
