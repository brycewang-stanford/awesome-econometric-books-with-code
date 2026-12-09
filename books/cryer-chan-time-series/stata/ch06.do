* Cryer and Chan (2nd ed.), Chapter 6 -- Model specification (ch06.do).
clear all
do tsa_setup.do
parity_open ch06

* Exhibits 6.5-6.16 -- ACF and PACF of the simulated series
tsaload ma1_1_s
pacf ex6_5_ma1_1 ma1_1_s 20
pbartlett ex6_6_ma1_1_se ma1_1_s 20
tsaload ma1_2_s
pacf ex6_6_ma1_2 ma1_2_s 20
tsaload ma2_s
pacf ex6_8_ma2 ma2_s 20
pbartlett ex6_9_ma2_se ma2_s 20
tsaload ar1_s
pacf ex6_9_ar1 ar1_s 20 yw
tsaload ar2_s
pacf ex6_11_ar2 ar2_s 20 yw
tsaload arma11_s
pacf ex6_13_arma11 arma11_s 20 yw

* Exhibits 6.18-6.21 -- oil price, differences of the random walk
tsaload oil_price
pacf ex6_18_oil oil_price 23
generate double lo = ln(oil_price)
generate double dlo = D.lo
drop in 1
replace t = _n
tsset t
pacf ex6_19_dloil dlo 23
pacf ex6_32_dloil dlo 22 yw
tsaload rwalk
generate double d1 = D.rwalk
generate double d2 = D2.rwalk
preserve
drop in 1/2
replace t = _n
tsset t
pacf ex6_20_d2rwalk d2 17
restore
drop in 1
replace t = _n
tsset t
pacf ex6_21_drwalk d1 17
pbartlett ex6_21_drwalk_se d1 17

* Section 6.4 -- ar(diff(rwalk)): Yule-Walker, order by AIC
pywaic sec6_4_ar_aic d1

* Section 6.4 -- ADF tests
tsaload rwalk
dfuller rwalk, lags(0)
psc sec6_4_adf_c0 r(Zt)
dfuller rwalk, trend lags(0)
psc sec6_4_adf_ct0 r(Zt)
dfuller rwalk, lags(8)
psc sec6_4_adf_c8 r(Zt)
dfuller rwalk, trend lags(8)
psc sec6_4_adf_ct8 r(Zt)

* Exhibits 6.26-6.30 -- larain, color, hare
tsaload larain
generate double ll = ln(larain)
pacf ex6_26_larain ll 20
tsaload color
pacf ex6_28_color color 15 yw
pbartlett ex6_25_color_se color 15
tsaload hare
generate double sh = sqrt(hare)
pacf ex6_29_hare sh 12 yw

* Exhibit 6.27 -- Box-Cox profile likelihood of the hare series (BoxCox.ar)
pboxcox ex6_27_boxcox hare

parity_close
