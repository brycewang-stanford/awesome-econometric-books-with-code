* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 3 (ch03.do).
clear all
do nts_setup.do
parity_open ch03

capture program drop plp
program define plp
    * plp <id> <y> <x> <degree> <h> <a1> ... <a5>: lpoly with a Gaussian
    * kernel evaluated at the five points, exported as a1 ... a5
    gettoken id 0 : 0
    gettoken y 0 : 0
    gettoken x 0 : 0
    gettoken deg 0 : 0
    gettoken h 0 : 0
    preserve
    tempvar at fit
    quietly gen double `at' = .
    local k 0
    foreach a of local 0 {
        local ++k
        quietly replace `at' = `a' in `k'
    }
    lpoly `y' `x', degree(`deg') kernel(gaussian) bwidth(`h') at(`at') generate(`fit') nograph
    local out
    forvalues j = 1/`k' {
        local out `out' a`j' `fit'[`j']
    }
    pnum `id' `out'
    restore
end

* 3.1 AR(1) of the quarterly changes of the mean unemployment duration
ldcsv q_unempdur
gen double dy = D.unempdur
arima dy, ar(1) noconstant $tight
parima ex3_2_unempdur_ar1

* Local-constant regression of dy(t) on dy(t-1), bandwidth 0.4163248
gen double ldy = L.dy
plp ex3_4_npreg dy ldy 0 0.4163248 -1 -0.5 0 0.5 1
* Lowess of dy(t) on dy(t-1) with R's span 2/3 (Stata's lowess has no
* robustness iterations); smoothed values at five rows and their mean
lowess dy ldy, bwidth(`=2/3') generate(lw) nograph
quietly summarize lw
pnum ex3_3_lowess s3 lw[3] s72 lw[72] s141 lw[141] s210 lw[210] s278 lw[278] mean r(mean)

* 3.2 Sunspot numbers: local polynomials of degree 0, 1, 2 on lag 2
ldcsv SN_y_tot_V2_0
quietly summarize sunspot
local h = 0.5 * r(sd)
gen double x2 = L2.sunspot
plp ex3_5_locpoly0 sunspot x2 0 `h' 20 50 80 120 160
plp ex3_5_locpoly1 sunspot x2 1 `h' 20 50 80 120 160
plp ex3_5_locpoly2 sunspot x2 2 `h' 20 50 80 120 160

* 3.3 GM excess returns on market excess returns; cubic = bs(degree = 3)
import delimited using "$csv/m_riskfree3m_6708.csv", clear asdouble
keep tmytm
gen t = _n
tempfile rf
save `rf'
ldcsv m_gmsp6708
merge 1:1 t using `rf', nogenerate
gen double rf = tmytm / (100 * 12)
gen double gmx = gm - rf
gen double spx = sp - rf
gen double sp2 = spx^2
gen double sp3 = spx^3
regress gmx spx
pex ex3_7_lm
regress gmx spx sp2 sp3
pex ex3_7_cubic

* 3.4 Weekly gasoline price changes, no constant
ldcsv w_gasoil_pc
regress pcgas pcgasm1 pcgasm2 pcoil pcoilm1, noconstant
pex ex3_10_gasoil_lm

parity_close
