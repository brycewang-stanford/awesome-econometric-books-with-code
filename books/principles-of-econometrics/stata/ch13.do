* Principles of Econometrics (5th ed.), Chapter 13: vector error correction
* and vector autoregressive models -- Stata reference run of chap13.do
* (Adkins and Hill).
clear all
do poe_setup.do
parity_open ch13

* Example 13.1  Cointegration of Australian and US GDP; an error correction model
use "$poe/gdp", clear
gen date = tq(1970q1) + _n - 1
tsset date
dfuller aus, regress lags(1)
psc ex13_1_aus_tau r(Zt)
dfuller usa, regress lags(3)
psc ex13_1_usa_tau r(Zt)
reg aus usa, noconst
pex ex13_1_coint
predict ehat, res
reg D.ehat L.ehat, noconst
pex ex13_1_adf
dfuller ehat, lags(0) noconst
psc ex13_1_eg_tau r(Zt)
regress D.aus L.ehat
pex ex13_1_ecm_aus
regress D.usa L.ehat
pex ex13_1_ecm_usa

* Example 13.2  A VAR for consumption and income
use "$poe/fred5", clear
gen date = qofd(dateid01)
tsset date
foreach v in consn y {
    forvalues p = 1/3 {
        qui reg L(0/`p').D.`v' L.`v'
        forvalues k = 1/3 {
            estat bgodfrey, lags(`k')
            psc ex13_2_`v'_adf`p'_bg`k' el(r(chi2), 1, 1)
        }
    }
}
dfuller consn, lags(3)
psc ex13_2_consn_tau r(Zt)
dfuller consn, lags(3) trend
psc ex13_2_consn_tau_trend r(Zt)
dfuller y, lags(1)
psc ex13_2_y_tau r(Zt)
dfuller y, lags(1) trend
psc ex13_2_y_tau_trend r(Zt)
reg consn y
pex ex13_2_coint
predict ehat, res
reg D.ehat L.ehat D.L.ehat, noconst
pex ex13_2_adf
reg D.consn D.L.consn D.L.y
pex ex13_2_eq_c
reg D.y D.L.consn D.L.y
pex ex13_2_eq_y
var D.consn D.y, lags(1)
pex ex13_2_var_c, eq(D_consn)
pex ex13_2_var_y, eq(D_y)
varlmar, mlag(2)
matrix L = r(lm)
psc ex13_2_lm1 L[1,2]
psc ex13_2_lm2 L[2,2]
quietly var D.consn D.y, lags(1/4)
varlmar, mlag(2)
matrix L = r(lm)
psc ex13_2_var4_lm1 L[1,2]
psc ex13_2_var4_lm2 L[2,2]
varsoc D.consn D.y, maxlag(5)
matrix S = r(stats)
forvalues p = 0/5 {
    psc ex13_2_soc`p'_aic S[`p'+1, 7]
    psc ex13_2_soc`p'_hqic S[`p'+1, 8]
    psc ex13_2_soc`p'_sbic S[`p'+1, 9]
}
* Orthogonalized impulse responses and FEVD of the VAR(1), 12 steps
quietly var D.consn D.y, lags(1)
capture erase "`c(tmpdir)'/poe13.irf"
irf create poe13, step(12) set("`c(tmpdir)'/poe13", replace)
use "`c(tmpdir)'/poe13.irf", clear
foreach imp in D.consn D.y {
    foreach res in D.consn D.y {
        local nm = subinstr("`=substr("`imp'", 3, .)'_`=substr("`res'", 3, .)'", ".", "", .)
        forvalues s = 0/12 {
            quietly summarize oirf if impulse == "`imp'" & response == "`res'" & step == `s', meanonly
            psc ex13_2_oirf_`nm'_s`s' r(mean)
            quietly summarize fevd if impulse == "`imp'" & response == "`res'" & step == `s', meanonly
            if `s' > 0 psc ex13_2_fevd_`nm'_s`s' r(mean)
        }
    }
}
parity_close
