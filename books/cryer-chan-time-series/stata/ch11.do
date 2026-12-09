* Cryer and Chan (2nd ed.), Chapter 11 -- Time series regression models (ch11.do).
* The simulated series are drawn by ch11_regression.py (run it first).
clear all
do tsa_setup.do
parity_open ch11

* Exhibits 11.5-11.8 -- additive outlier
simload ex11_5
arima y, ar(1) $tight
parima ex11_6_m1
arima y ao, ar(1) $tight
parima ex11_7_m2
arima y ao, ar(1) ma(1) $tight
parima ex11_8_m3

* Exhibit 11.11 -- simulated cross-correlations
simload ex11_11
pccf ex11_11_ccf x y 16

* Exhibits 11.15-11.16 -- milk and electricity
tsaload electricity
generate double lel = ln(electricity)
keep if time >= 1994 - 1e-9
keep lel
generate t = _n
tempfile el
save `el'
tsaload milk
merge 1:1 t using `el', nogenerate
tsset t
pccf ex11_15_ccf milk lel 18
generate double dm = DS12.milk
generate double de = DS12.lel
keep if !missing(dm)
replace t = _n
tsset t
regress dm L(1/13).dm
generate double fm = dm
generate double fe = de
forvalues j = 1/13 {
    replace fm = fm - _b[L`j'.dm] * L`j'.dm
    replace fe = fe - _b[L`j'.dm] * L`j'.de
}
keep if t > 13
replace t = _n
tsset t
pccf ex11_16_prewhite fm fe 17

* Exhibits 11.17-11.20 -- bluebird potato chips
tsaload bluebird
regress log_sales price
pex ex11_17_lm
predict double u, residuals
pacf ex11_17_resid u 20 yw
arima log_sales price, ar(1) ma(1/4) $tight
parima ex11_20_m2

* Exhibits 11.18-11.19 -- MA(1) and MA(3) (then AR(1)) fixed at zero
arima log_sales price, ar(1) ma(2 4) $tight
parima ex11_18_m3
arima log_sales price, ma(2 4) $tight
parima ex11_19_m4

* Exhibit 11.21 -- Denver boardings
tsaload boardings
arima log_boardings log_price, ar(1) mar(1,12) $tight
parima ex11_21_boardings

* Exhibit 11.22 -- MA(3) with theta1 = theta2 = 0 and an additive outlier at t = 32
generate outlier = t == 32
arima log_boardings log_price outlier, ar(1) ma(3) mar(1,12) $tight
parima ex11_22_m2

parity_close
