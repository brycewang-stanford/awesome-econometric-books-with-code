* FPP, the Pythonic Way -- Chapter 9, ARIMA models (ch09.do).
* Run ch09_arima.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch09

* 9.1 Google 2015: Ljung-Box of the differences, KPSS with 5 lags
fpload ch09_google
gen double dy = D.y
wntestq dy, lags(10)
pnum sec9_1_goog_lb q r(stat)
kpss y, maxlag(5) notrend
scalar k1 = r(kpss5)
kpss dy, maxlag(5) notrend
pnum sec9_1_goog_kpss level k1 diff r(kpss5)

* 9.7 Egyptian exports: ARIMA(2,0,1) with a mean, AR(4)
fpload ch09_egypt
fparima y, arima(2,0,1)
parima sec9_7_egypt_201
pic sec9_7_egypt_201_ic
parfc sec9_7_egypt_201_fc, h(10)
fparima y, arima(4,0,0)
parima sec9_7_egypt_400
pic sec9_7_egypt_400_ic

* Central African Republic exports
fpload ch09_caf
foreach o in 210 013 212 310 {
    local p = substr("`o'", 1, 1)
    local q = substr("`o'", 3, 1)
    fparima y, arima(`p',1,`q') noconstant
    parima sec9_7_caf_`o'
    pic sec9_7_caf_ic m`o'_
}
predict double e, residuals
wntestq e, lags(10)
pnum sec9_7_caf_lb q r(stat)
parfc sec9_7_caf_fc, h(10) d(1)

* 9.9 US leisure and hospitality employment
fpload ch09_leisure
fparima y, arima(0,1,2) sarima(0,1,1,12) noconstant
parima sec9_9_leisure_012011
pic sec9_9_leisure_ic m012011_
fparima y, arima(2,1,0) sarima(0,1,1,12) noconstant
parima sec9_9_leisure_210011
pic sec9_9_leisure_ic m210011_
fparima y, arima(2,1,0) sarima(1,1,1,12) noconstant
* Newton-Raphson ends at the non-invertible twin of the seasonal MA
* (theta about -1.33 = 1/-0.75, same likelihood); restart it from the
* invertible point (theta -> 1/theta, sigma -> sigma*|theta|)
if abs(_b[ARMA12:L.ma]) > 1 {
    matrix b0 = e(b)
    local j = colnumb(b0, "ARMA12:L.ma")
    local th = b0[1, `j']
    matrix b0[1, `j'] = 1 / `th'
    matrix b0[1, colsof(b0)] = b0[1, colsof(b0)] * abs(`th')
    arima y, arima(2,1,0) sarima(1,1,1,12) noconstant from(b0, copy) technique(nr) iterate(60) vce(opg)
}
parima sec9_9_leisure_210111
pic sec9_9_leisure_ic m210111_
predict double e, residuals
wntestq e, lags(24)
pnum sec9_9_leisure_lb q r(stat)
parfc sec9_9_leisure_fc, h(36) d(1) sd(1) s(12)

* Corticosteroid (H02) sales: nine candidates by AICc, then the chosen one
fpload ch09_h02
local cands 300210 301210 302210 301110 301011 301012 301111 303011 302011 ///
    210010 210011 210110 211011 212011 213011 214011
forvalues i = 1/9 {
    local c : word `i' of `cands'
    local o = substr("`c'", 1, 1) + "," + substr("`c'", 2, 1) + "," + substr("`c'", 3, 1)
    local so = substr("`c'", 4, 1) + "," + substr("`c'", 5, 1) + "," + substr("`c'", 6, 1)
    * ARIMA(3,0,3)(0,1,1): from its own start (fparima) arima stops at a lower
    * local maximum (252.198), so arimams.ado also starts it from 100 random
    * points; this is not Stata's default run
    if "`c'" == "303011" arimams y, spec(arima(`o') sarima(`so',12) noconstant) starts(100) seed(2) fit($msfit)
    else fparima y, arima(`o') sarima(`so',12) noconstant
    local k = colsof(e(b))
    * ARIMA(3,0,1)(0,1,2): fparima ends outside the stationary region, see below
    if "`c'" != "301012" pnum sec9_9_h02_aicc m`c' -2*e(ll)+2*`k'+2*`k'*(`k'+1)/(e(N)-`k'-1)
}
* ARIMA(3,0,1)(0,1,2): the direct Newton-Raphson start of fparima does not
* converge and ends at an explosive AR part (largest eigenvalue 1.023, log
* likelihood 250.093); from arima's own BHHH solution it reaches the
* stationary one (250.042), which also gives this model's AICc
quietly arima y, arima(3,0,1) sarima(0,1,2,12) noconstant
matrix b0 = e(b)
capture noisily arima y, arima(3,0,1) sarima(0,1,2,12) noconstant from(b0, copy) technique(nr) ///
    nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(60) vce(opg)
estat aroots, nograph
parima sec9_9_h02_301012
local k = colsof(e(b))
pnum sec9_9_h02_aicc m301012 -2*e(ll)+2*`k'+2*`k'*(`k'+1)/(e(N)-`k'-1)
predict double e, residuals
wntestq e, lags(36)
pnum sec9_9_h02_lb q r(stat)
parfc sec9_9_h02_fc, h(24) sd(1) s(12)

* All sixteen fitted without the last 24 months, ranked by test RMSE
local n = _N
foreach c of local cands {
    local o = substr("`c'", 1, 1) + "," + substr("`c'", 2, 1) + "," + substr("`c'", 3, 1)
    local so = substr("`c'", 4, 1) + "," + substr("`c'", 5, 1) + "," + substr("`c'", 6, 1)
    * several maxima here too: the three models with q > 2 from many starts
    if inlist("`c'", "303011", "213011", "214011") ///
        arimams y if t <= `n' - 24, spec(arima(`o') sarima(`so',12) noconstant) starts(100) seed(2) fit($msfit)
    else fparima y if t <= `n' - 24, arima(`o') sarima(`so',12) noconstant
    tempvar f sq
    quietly predict double `f', y dynamic(`=`n'-23')
    quietly gen double `sq' = (y - `f')^2 if t > `n' - 24
    quietly summarize `sq', meanonly
    pnum sec9_9_h02_rmse m`c' sqrt(r(mean))
}

* 9.10 Cement, 1988Q1-2007Q4: ARIMA(1,0,1)(2,1,1)_4 with drift
fpload ch09_cement
keep if train == 1
fparima y, arima(1,0,1) sarima(2,1,1,4)
parima sec9_10_cement
predict double e, residuals
wntestq e, lags(16)
pnum sec9_10_cement_lb q r(stat)
* a seasonal moving-average coefficient near -1: finite-sample standard errors
parfc sec9_10_cement_fc, h(10) sd(1) s(4) exact

parity_close
