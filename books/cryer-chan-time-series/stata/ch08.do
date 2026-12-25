* Cryer and Chan (2nd ed.), Chapter 8 -- Model diagnostics (ch08.do).
clear all
do tsa_setup.do
parity_open ch08

* Exhibits 8.1, 8.9-8.12 -- color AR(1)
tsaload color
arima color, ar(1) $tight
parima ex8_1_color_ar1
predict double e, residuals
pacf ex8_9_color_acf e 15
plb ex8_12_color_lb e 1 6 12 15

* Exhibits 8.13-8.15 -- overfitting
arima color, ar(1/2) $tight
parima ex8_13_color_ar2
arima color, ar(1) ma(1) $tight
parima ex8_14_color_arma11
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arima color, ar(1/2) ma(1) $tight
parima ex8_15_color_arma21

* Exhibit 8.10 -- hare AR(2)
tsaload hare
generate double sh = sqrt(hare)
arima sh, ar(1/2) $tight
parima ex8_10_hare_ar2
predict double e, residuals
pacf ex8_10_hare_acf e 14

* Exhibit 8.5 -- hare AR(3) with phi2 = 0 (R's fixed=c(NA,0,NA,NA))
arima sh, ar(1 3) $tight
parima ex8_5_hare_ar13

* Exhibit 8.3 -- log oil IMA(1,1)
tsaload oil_price
generate double lo = ln(oil_price)
arima D.lo, ma(1) noconstant $tight
predict double e, residuals
drop in 1
replace t = _n
tsset t
plb ex8_3_oil_lb e 1 6 12 24

parity_close
