* Enders, Applied Econometric Time Series (4th ed.), Chapter 2 (ch02.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch02

* page 56: Worksheet 2.1, MA(infinity) weights of an ARMA(2,1) (no Stata command: Mata recursion)
mata:
    // p[j+1] = psi_j, with psi_0 = 1
    p = J(50, 1, 0)
    p[1] = 1
    p[2] = 0.5 + 1.6 * p[1]
    for (j = 2; j <= 49; j++) p[j+1] = 1.6 * p[j] - 0.9 * p[j-1]
    st_matrix("PSI", p[|2 \ 50|])
end
forvalues j = 1/49 {
    pnum sec2_56_psi psi`j' PSI[`j',1]
}

* pages 70-76: simulated series
import delimited using "$csv/sim_2.csv", clear asdouble
gen t = _n
tsset t
pacx sec2_70_acf_y1 y1 20
pacx sec2_70_acf_y2 y2 20
arima y1, ar(1) noconstant $tight
parll sec2_70_y1_ar1
presq sec2_70_y1_ar1_q 1 8 16 24
arima y1, ar(1) ma(12) noconstant $tight
parll sec2_70_y1_ar1_ma12
presq sec2_70_y1_ar1_ma12_q 2 8 16 24
arima y2, ar(1) noconstant $tight
parll sec2_70_y2_ar1
presq sec2_70_y2_ar1_q 1 8 16 24
arima y2, ar(1) ma(1) noconstant $tight
parll sec2_70_y2_arma11
presq sec2_70_y2_arma11_q 2 8 16 24
arima y2, ar(1/2) noconstant $tight
parll sec2_70_y2_ar2
presq sec2_70_y2_ar2_q 2 8 16 24
arima y3, ar(1/2) noconstant $tight
parll sec2_70_y3_ar2
presq sec2_70_y3_ar2_q 2 8 16 24
arima y3, ar(1/2) ma(16) $tight
parll sec2_70_y3_ar2_ma16
arima y3 if t >= 50, ar(1/2) noconstant $tight
parll sec2_70_y3_ar2_late
presq sec2_70_y3_ar2_late_q 2 8 16 24

* pages 88-96: the interest-rate spread
import delimited using "$csv/quarterly.csv", clear asdouble
gen t = _n
tsset t
gen double y = r5 - tbill
pacx sec2_88_acf y 12
plb sec2_88_acf_q y 0 4 8 12
arima y if t >= 8, ar(1/7) $tight
parll sec2_88_ar7
presq sec2_88_ar7_q 7 4 8 12
arima y if t >= 8, ar(1/6) $tight
parll sec2_88_ar6
presq sec2_88_ar6_q 6 4 8 12
arima y if t >= 8, ar(1/2) $tight
parll sec2_88_ar2
presq sec2_88_ar2_q 2 4 8 12
arima y if t >= 8, ar(1) ma(1) $tight
parll sec2_88_arma11
presq sec2_88_arma11_q 2 4 8 12
arima y if t >= 8, ar(1/2) ma(1) $tight
parll sec2_88_arma21
presq sec2_88_arma21_q 3 4 8 12
arima y if t >= 8, ar(1 2 7) $tight
parll sec2_88_ar127
presq sec2_88_ar127_q 3 4 8 12
arima y if t >= 8, ar(1 2) ma(1 7) $tight
parll sec2_88_arma217
presq sec2_88_arma217_q 4 4 8 12

* out-of-sample: 50 one-step forecasts, each model re-estimated on t <= origin
local h 50
local n = _N
gen double f_ar7 = .
gen double f_arma = .
forvalues i = 1/`h' {
    local last = `n' - `h' + `i' - 1
    quietly arima y in 1/`last', ar(1/7) $tight
    quietly predict double tmp, y
    quietly replace f_ar7 = tmp in `=`last'+1'
    drop tmp
    quietly arima y in 1/`last', ar(1 2) ma(1 7) $tight
    quietly predict double tmp, y
    quietly replace f_arma = tmp in `=`last'+1'
    drop tmp
}
gen double e_ar7 = y - f_ar7
gen double e_arma = y - f_arma
gen double se_ar7 = e_ar7^2
gen double se_arma = e_arma^2
quietly summarize f_ar7
local m1 = r(mean)
quietly summarize f_arma
local m2 = r(mean)
quietly summarize se_ar7
local s1 = r(mean)
quietly summarize se_arma
local s2 = r(mean)
pnum sec2_88_fc mean_ar7 `m1' mean_arma `m2' mse_ar7 `s1' mse_arma `s2' first_ar7 f_ar7[`=`n'-`h'+1'] first_arma f_arma[`=`n'-`h'+1']
regress y f_ar7
pex sec2_88_eval_ar7
test (_cons = 0) (f_ar7 = 1)
ptest sec2_88_eval_ar7_test
regress y f_arma
pex sec2_88_eval_arma
test (_cons = 0) (f_arma = 1)
ptest sec2_88_eval_arma_test
* Granger-Newbold: correlation of the sum and the difference of the errors
gen double gx = e_ar7 + e_arma
gen double gz = e_ar7 - e_arma
quietly correlate gx gz
psc sec2_88_gn r(rho)/sqrt((1-r(rho)^2)/(`h'-1))
* Diebold-Mariano, squared-error loss, h = 1: mean of d over sqrt(gamma0/H), gamma0 with divisor H
gen double d = se_ar7 - se_arma
quietly summarize d
psc sec2_88_dm r(mean)/sqrt(r(Var)*(r(N)-1)/r(N)/r(N))

* pages 98-102: seasonality in M1
gen double lx = ln(m1nsa)
gen double dlx = D.lx
gen double sdlx = S4.D.lx
pacx sec2_98_acf_dlx dlx 24
pacx sec2_98_acf_sdlx sdlx 24
arima sdlx if t >= 11, ar(1) mma(1,4) $tight
parll sec2_98_ar1_sma1
presq sec2_98_ar1_sma1_q 2 4 8 12
arima sdlx if t >= 11, ar(1) mar(1,4) $tight
parll sec2_98_ar1_sar1
presq sec2_98_ar1_sar1_q 2 4 8 12
arima sdlx if t >= 11, ma(1) mma(1,4) $tight
parll sec2_98_ma1_sma1
presq sec2_98_ma1_sma1_q 2 4 8 12
arima lx, arima(1,1,0) sarima(0,1,1,4) noconstant $tight
parll sec2_98_lx
tsappend, add(12)
predict double flx, y dynamic(`=`n'+1')
forvalues j = 1/12 {
    pnum sec2_98_lx_forecast f`j' flx[`=`n'+`j'']
}

* pages 106-108: parameter instability
import delimited using "$csv/y_break.csv", clear asdouble
gen t = _n
tsset t
gen double y = y_break
gen double d100 = t > 100
gen double d100ylag = d100*L.y
regress y L.y
pex sec2_106_ar1
estat sbcusum
psc sec2_106_cusum r(cusum)
regress y L.y d100
pex sec2_106_dummy
regress y L.y d100 d100ylag
pex sec2_106_dummies
test d100 d100ylag
ptest sec2_106_dummies_test

parity_close
