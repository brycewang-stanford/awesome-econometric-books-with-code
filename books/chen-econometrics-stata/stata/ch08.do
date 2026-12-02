* 陈强《计量经济学及Stata应用》(2nd ed.), Chapter 8 -- autocorrelation:
* Breusch-Godfrey, Ljung-Box Q and Durbin-Watson tests, Newey-West standard
* errors and FGLS (Cochrane-Orcutt, Prais-Winsten) on the ice-cream data
* (Chapter_08.do, section 8.5).
clear all
do cq_setup.do
parity_open ch08

use "$cq/icecream.dta", clear
tsset time
reg consumption temp price income
pex sec8_5_ols
predict e1, r
estat bgodfrey
pnum sec8_5_bg chi2 el(r(chi2),1,1) df el(r(df),1,1)
estat bgodfrey, nomiss0
pnum sec8_5_bg_nomiss0 chi2 el(r(chi2),1,1) df el(r(df),1,1)
wntestq e1
pnum sec8_5_q Q r(stat) df r(df)
corrgram e1
local L = r(lags)
forvalues k = 1/`L' {
    pnum sec8_5_corrgram ac`k' el(r(AC),1,`k') pac`k' el(r(PAC),1,`k') q`k' el(r(Q),1,`k')
}
quietly reg consumption temp price income
estat dwatson
psc sec8_5_dw r(dw)

newey consumption temp price income, lag(3)
pex sec8_5_newey3
newey consumption temp price income, lag(6)
pex sec8_5_newey6

prais consumption temp price income, corc
pex sec8_5_corc
pnum sec8_5_corc_rho ar1 e(rho) dw0 e(dw_0) dw e(dw) N e(N)
prais consumption temp price income, nolog
pex sec8_5_prais
pnum sec8_5_prais_rho ar1 e(rho) dw0 e(dw_0) dw e(dw) N e(N)

reg consumption temp L.temp price income
pex sec8_5_ols_ltemp
estat bgodfrey
pnum sec8_5_ltemp_bg chi2 el(r(chi2),1,1) df el(r(df),1,1)
estat dwatson
psc sec8_5_ltemp_dw r(dw)

parity_close
