* Principles of Econometrics (5th ed.), Chapter 12: regression with time-series
* data, nonstationary variables -- Stata reference run of chap12.do (Adkins
* and Hill).
clear all
do poe_setup.do
parity_open ch12

* Example 12.1  Summary statistics of GDP and US interest rates by period
use "$poe/gdp5", clear
generate date = qofd(dateid01)
format date %tq
tsset date
gen dgdp = D.gdp
preserve
keep if date <= tq(2000q3)
psum ex12_1_gdp_early gdp dgdp
restore
preserve
keep if date > tq(2000q3)
psum ex12_1_gdp_late gdp dgdp
restore
use "$poe/usdata5", clear
generate date = mofd(dateid01)
format date %tm
tsset date
foreach v in infn ffr br {
    gen d`v' = D.`v'
}
preserve
keep if tin(1954m8,1985m10)
psum ex12_1_us_early infn ffr br dinfn dffr dbr
restore
preserve
keep if tin(1985m11,2016m12)
psum ex12_1_us_late infn ffr br dinfn dffr dbr
restore

* Example 12.2  A deterministic trend for wheat yield and rainfall (Toodyay)
use "$poe/toody5", clear
tsset year
gen l_y = ln(y)
reg l_y year
pex ex12_2_trend
reg rain year
pex ex12_2_rain
gen sq_rain = rain^2
reg l_y t rain sq_rain
pex ex12_2
reg l_y t
predict e_ly, resid
reg rain t
predict e_rain, resid
reg sq_rain t
predict e_rain2, resid
reg e_ly e_rain e_rain2, noconst
pex ex12_2_detrended

* Example 12.3  A spurious regression
use "$poe/spurious", clear
gen time = _n
tsset time
regress rw1 rw2
pex ex12_3
estat bgodfrey
psc ex12_3_bg el(r(chi2), 1, 1)

* Example 12.4  Dickey-Fuller tests for the Federal funds and bond rates
use "$poe/usdata5", clear
generate date = mofd(dateid01)
format date %tm
tsset date
foreach v in ffr br {
    reg D.`v' L.`v' D.L(1/2).`v'
    pex ex12_4_`v'
    dfuller `v', lags(2) regress
    psc ex12_4_`v'_tau r(Zt)
    psc ex12_4_`v'_p r(p)
}

* Example 12.5  GDP with a trend
use "$poe/gdp5", clear
generate date = qofd(dateid01)
format date %tq
tsset date
gen t = _n
reg D.gdp t L.gdp D.L(1/2).gdp
pex ex12_5
dfuller gdp, trend lags(2) regress
psc ex12_5_tau r(Zt)
psc ex12_5_p r(p)

* Example 12.6  Wheat yield; DF-GLS and Phillips-Perron tests
use "$poe/toody5", clear
gen l_y = ln(y)
tsset year
reg D.l_y t L.l_y
pex ex12_6
dfuller l_y, trend lags(0) regress
psc ex12_6_tau r(Zt)
use "$poe/usdata5", clear
generate date = mofd(dateid01)
format date %tm
tsset date
foreach v in ffr br {
    dfgls `v', maxlag(4)
    matrix R = r(results)
    forvalues j = 1/4 {
        psc ex12_6_dfgls_`v'_lag`=R[`j',1]' R[`j',5]
    }
    pperron `v', regress
    psc ex12_6_pp_`v'_zt r(Zt)
    psc ex12_6_pp_`v'_zrho r(Zrho)
}

* Example 12.7  The differences are stationary
foreach v in ffr br {
    dfuller D.`v', lags(1) noconstant regress
    psc ex12_7_`v'_tau r(Zt)
}

* Example 12.8  Are the bond and funds rates cointegrated?
regress br ffr
pex ex12_8
predict ehat, residual
regress D.ehat L.ehat L.D.ehat L2.D.ehat, noconstant
pex ex12_8_adf
dfuller ehat, noconstant lags(2)
psc ex12_8_tau r(Zt)
drop ehat

* Example 12.9  An error correction model by NLS
gen Db = D.br
nl (Db = -{alpha}*(L.br-{beta1}-{beta2}*L.ffr) + {gamma1}*L.Db + {gamma2}*L2.Db + ///
    {delta0}*D.ffr + {delta1}*D.L.ffr + {delta2}*D.L2.ffr + {delta3}*D.L3.ffr + ///
    {delta4}*D.L4.ffr), variables(L.br L.Db L2.Db L.ffr D.L.ffr D.L2.ffr D.L3.ffr D.L4.ffr)
pall ex12_9
gen ehat = L.br - _b[beta1:_cons]-_b[beta2:_cons]*L.ffr
reg D.ehat L.ehat L.D.ehat L2.D.ehat, noconst
pex ex12_9_adf

* Example 12.10  Consumption and income since 1985
use "$poe/cons_inc", clear
generate date = qofd(dateid01)
format date %tq
tsset date
keep if date >= tq(1985q1)
reg D.cons t L.cons L.D.cons
pex ex12_10_adf_cons
foreach v in cons y {
    dfuller `v', lags(1) trend regress
    psc ex12_10_`v'_tau r(Zt)
}
reg cons t y
pex ex12_10_coint
predict ehat_c, resid
dfuller ehat_c, lags(1) regress noconst
psc ex12_10_eg_tau r(Zt)
foreach v in cons y {
    dfuller D.`v', regress
    psc ex12_10_d`v'_tau r(Zt)
}
reg D.cons D.y L.D.cons
pex ex12_10_diff
parity_close
