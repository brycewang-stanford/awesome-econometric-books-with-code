* Baltagi, Econometric Analysis of Panel Data (6th ed.), Chapter 2:
* the one-way error component model (Tables 2.1, 2.5, 2.6-2.10).
clear all
do bal_setup.do
parity_open ch02

capture program drop xtone
program define xtone
    * xtone <prefix> <y> <x...>: OLS, between, within, RE (Swamy-Arora),
    * RE by ML and population-averaged (GEE) fits, as in Negash's do-file
    gettoken p 0 : 0
    quietly regress `0'
    pex `p'_ols
    quietly xtreg `0', be
    pex `p'_be
    quietly xtreg `0', fe
    pex `p'_fe
    psc `p'_fe_F e(F_f)
    quietly xtreg `0', re theta
    pex `p'_re
    pnum `p'_re_sig sigma_u e(sigma_u) sigma_e e(sigma_e) rho_u e(rho) theta e(theta)
    quietly xtreg `0', mle
    pxall `p'_mle
    psc `p'_mle_ll e(ll)
    psc `p'_mle_lr e(chi2_c)
    quietly xtreg `0', pa
    pex `p'_pa
end

* Table 2.1: Grunfeld investment
import delimited using "$csv/grunfeld.csv", clear asdouble
xtset firm year
xtone ex2_1 invest value cap

* Table 2.5: gasoline demand
import delimited using "$csv/gasoline.csv", clear asdouble
xtset country2 year
xtone ex2_5 lgaspcar lincomep lrpmg lcarpcap

* Tables 2.6-2.10: public capital productivity (Munnell)
import delimited using "$csv/produc.csv", clear asdouble
xtset statenum year
xtone ex2_6 lny lnk1 lnk2 lnl u

parity_close
