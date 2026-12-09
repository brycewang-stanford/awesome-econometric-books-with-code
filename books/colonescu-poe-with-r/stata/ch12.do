* Colonescu, Principles of Econometrics with R, Chapter 12 (ch12.do).
clear all
do rp_setup.do
parity_open ch12

import delimited "$rp/sim_ch12.csv", clear
gen y = sum(cond(_n == 1, 0, vy))
gen x = sum(cond(_n == 1, 0, vx))
regress y x in 300/1000
pex sec12_2

use "$rp/usa.dta", clear
gen t = _n
tsset t
dfuller f, trend lags(10)
local af = r(Zt)
dfuller b, trend lags(10)
local ab = r(Zt)
dfuller D.f, trend lags(2)
local adf = r(Zt)
dfuller D.b, trend lags(1)
pnum sec12_3_adf f `af' b `ab' df `adf' db r(Zt)
regress D.f L.f L.D.f
pex sec12_3_fdyn
regress D.b L.b L.D.b
pex sec12_3_bdyn
regress D2.f L.D.f, noconstant
pex sec12_3_dfdyn
regress D2.b L.D.b, noconstant
pex sec12_3_dbdyn

regress b f
pex sec12_4_fb
predict e, resid
regress D.e L.e L.D.e, noconstant
pex sec12_4_adf
* tseries::po.test(cbind(b, f)): Phillips-Ouliaris Z(alpha) is the Phillips-Perron
* Z(rho) of the cointegrating residuals without a constant, Bartlett lag
* trunc(n/100) = 1 (po.test's lshort)
quietly regress b f
predict double e_po, resid
pperron e_po, noconstant lags(1)
psc sec12_4_po r(Zrho)

* forecast::ndiffs: difference while the KPSS test (5%: statistic above 0.463) rejects
gen Df = D.f
gen Db = D.b
gen De = D.e
gen D2f = D2.f
gen D2b = D2.b
gen D2e = D2.e
foreach v in f b e {
    rpkpss `v'
    local k_`v' = r(stat)
    rpkpss D`v'
    local k_d`v' = r(stat)
    local nd_`v' = 0
    if `k_`v'' > 0.463 {
        local nd_`v' = 1
        if `k_d`v'' > 0.463 {
            local nd_`v' = 2   // max.d = 2
        }
    }
}
pnum sec12_3_ndiffs nd_f `nd_f' nd_b `nd_b' nd_e `nd_e' kpss_f `k_f' kpss_df `k_df' kpss_b `k_b' kpss_db `k_db' kpss_e `k_e' kpss_de `k_de'

regress L.b L.f
local b1 = _b[_cons]
local b2 = _b[L.f]
regress b L.b f L.f
local a = 1 - _b[L.b]
local d0 = _b[f]
local d1 = _b[L.f]
gen Lb = L.b
gen Lf = L.f
gen LDf = L.D.f
nl (Db = -{a}*(Lb - {b1} - {b2}*Lf) + {d0}*Df + {d1}*LDf) if !missing(LDf), ///
   initial(a `a' b1 `b1' b2 `b2' d0 `d0' d1 `d1')
pall sec12_5_ecm
gen eq = Lb - _b[/b1] - _b[/b2]*Lf
regress D.eq L.eq L.D.eq, noconstant
pex sec12_5_adf

parity_close
