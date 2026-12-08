* Cryer and Chan (2nd ed.), Chapter 10 -- Seasonal models (ch10.do).
clear all
do tsa_setup.do
parity_open ch10

tsaload co2
pacf ex10_10_acf co2 36
generate double d = D.co2
generate double dd = DS12.co2
preserve
keep if !missing(d)
replace t = _n
tsset t
pacf ex10_12_acf_d d 36
keep if !missing(dd)
replace t = _n
tsset t
pacf ex10_13_acf_dd dd 36
restore

* Exhibits 10.14-10.17 -- the airline model
tsappend, add(48)
arima co2, arima(0,1,1) sarima(0,1,1,12) noconstant $tight
parima ex10_14_m1
pfc ex10_20_fc co2 133 48 nose
predict double e, residuals
preserve
keep if t >= 14 & t <= 132
replace t = _n
tsset t
pacf ex10_15_resid_acf e 36
plb ex10_17_lb e 2 12 24 36
restore

* Exhibit 10.18 -- ARIMA(0,1,2)x(0,1,1)_12
arima co2, arima(0,1,2) sarima(0,1,1,12) noconstant $tight
parima ex10_18_m2

parity_close
