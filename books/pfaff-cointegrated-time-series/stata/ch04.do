* Pfaff, Chapter 4 (listings 4-1 to 4-4): spurious regression, the
* Engle-Granger ECM, Johansen's test and the VECM on simulated series (NumPy
* draws written by ch04_cointegration.py). The VAR-form diagnostics of
* listing 4-4 (arch.test, serial.test, normality.test) have no StatsPAI
* counterpart and are not run.
clear all
do pf_setup.do
parity_open ch04
capture erase ch04_irf.irf

* 4.1 spurious regression
import delimited using "$sim/ch04_spurious.csv", clear asdouble
generate t = _n
tsset t
regress y1 y2
pex ex4_1_spurious
estat dwatson
pnum ex4_1_dw dw r(dw) r2 e(r2)

* 4.2 Engle-Granger two-step ECM
import delimited using "$sim/ch04_ecm.csv", clear asdouble
generate t = _n
tsset t
regress y2 y1
pex ex4_2_lr
predict double e, residuals
regress D.y2 L.e LD.y1 LD.y2
pex ex4_2_ecm

* 4.3 Johansen test and VECM
import delimited using "$sim/ch04_jo.csv", clear asdouble
generate t = _n
tsset t
vecrank y1 y2 y3, lags(2) max
pjo ex4_3_cajo
vec y1 y2 y3, lags(2) rank(2)
psc ex4_3_ll e(ll)
pbeta ex4_3_beta
foreach x in y1 y2 y3 {
    pex ex4_3_vec_`x', eq(D_`x')
}
vecnorm, jbera skewness kurtosis
foreach m in jb skewness kurtosis {
    matrix N = r(`m')
    local tn = cond("`m'"=="jb","jarque-bera","`m'")
    local c = cond("`m'"=="jb", 1, colnumb(N, "chi2"))
    local i = 0
    foreach x in D_y1 D_y2 D_y3 ALL {
        local ++i
        pnum ex4_4_norm chi2_`tn'_`x' N[`i',`c']
    }
}

* 4.4 forecasts, orthogonalised impulse responses, FEVD
fcast compute F_, step(10)
foreach x in y1 y2 y3 {
    foreach h in 1 2 5 10 {
        pnum ex4_4_fcast `x'_`h' F_`x'[250+`h']
        pnum ex4_4_fcast_se `x'_`h' F_`x'_se[250+`h']
    }
}
irf create vec, set(ch04_irf) step(10)
irf table oirf, noci
irf table fevd, noci
use ch04_irf.irf, clear
sort impulse response step
forvalues i = 1/`=_N' {
    local s = step[`i']
    local imp = impulse[`i']
    local res = response[`i']
    if inlist(`s', 0, 1, 2, 5, 10) pnum ex4_4_oirf `imp'_`res'_`s' oirf[`i']
    if inlist(`s', 1, 2, 5, 10) pnum ex4_4_fevd `imp'_`res'_`s' fevd[`i']
}
erase ch04_irf.irf
parity_close
