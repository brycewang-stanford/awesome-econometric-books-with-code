* Enders, Applied Econometric Time Series (4th ed.), Chapter 5 (ch05.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch05

capture program drop pvarsoc
program define pvarsoc
    * pvarsoc <id> <maxlag>: LL, AIC, HQIC, SBIC of each lag of the last varsoc
    args id p
    tempname S
    matrix `S' = r(stats)
    forvalues i = 1/`=`p'+1' {
        local l = `i' - 1
        pnum `id' ll`l' `S'[`i',2] aic`l' `S'[`i',7] hqic`l' `S'[`i',8] sbic`l' `S'[`i',9]
    }
end

* page 260
import delimited using "$csv/terrorism.csv", clear asdouble
gen t = _n
tsset t
regress transnational L(1/2).transnational
pex sec5_260_ar2

* pages 290-294: Italy
import delimited using "$csv/italy.csv", clear asdouble
gen t = _n
tsset t
arima slitaly L.attkit if t >= 2, ar(1/2) $tight
parll sec5_277_armax
regress slitaly L(1/2).slitaly L.attkit, noconstant
pex sec5_277_m2
regress slitaly L(1/2).slitaly attkit, noconstant
pex sec5_277_m3
regress slitaly L(1/2).attkit, noconstant
pex sec5_277_m4
regress slitaly L.slitaly L(1/2).attkit, noconstant
pex sec5_277_m5

* pages 309-313: VAR of terrorism (1979Q4 = observation 40)
import delimited using "$csv/terrorism.csv", clear asdouble
gen t = _n
tsset t
rename domestic dom
rename transnational trans
regress D.dom L.dom L(1/2).D.dom if t >= 40
pex sec5_309_adf_dom
regress D.trans L.trans L.D.trans if t >= 40
pex sec5_309_adf_trans
preserve
keep if t >= 40
replace t = _n
tsset t
dfgls dom, notrend maxlag(2)
matrix R = r(results)
psc sec5_309_ers_dom R[1,5]
dfgls trans, notrend maxlag(1)
matrix R = r(results)
psc sec5_309_ers_trans R[1,5]
restore
varsoc dom trans if t >= 40, maxlag(4)
pvarsoc sec5_309_varsoc 4
var dom trans if t >= 40, lags(1/3)
pvar sec5_309_var
local irff "`c(tmpdir)'/aets_ch05_`c(current_time)'.irf"
local irff = subinstr("`irff'", ":", "", .)
irf set "`irff'", replace
irf create v1, step(12) replace
preserve
use "`irff'", clear
keep if inlist(step, 1, 4, 8, 12)
forvalues i = 1/`=_N' {
    local imp = impulse[`i']
    local res = response[`i']
    local s = step[`i']
    pnum sec5_309_fevd fevd_`imp'_`res'_`s' fevd[`i']
}
restore
irf set, clear
erase "`irff'"

* pages 323-326: structural VAR (enders_holt); svar's default tolerances stop short of the maximum
import delimited using "$csv/enders_holt.csv", clear asdouble
drop if missing(r)
gen t = _n
tsset t
varsoc pe ex r pg, maxlag(12)
pvarsoc sec5_323_varsoc 12
var pe ex r pg, lags(1/4)
pvar sec5_323_var
matrix I4 = I(4)
matrix B1 = (.,0,0,0 \ 0,.,0,0 \ 0,0,.,0 \ .,.,.,.)
matrix B2 = (.,0,0,0 \ 0,.,.,0 \ 0,0,.,0 \ .,.,.,.)
svar pe ex r pg, lags(1/4) aeq(I4) beq(B1) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-16)
psvar sec5_323_svar1 B B1
psc sec5_323_svar1_lr e(chi2_oid)
svar pe ex r pg, lags(1/4) aeq(I4) beq(B2) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-16)
psvar sec5_323_svar2 B B2
psc sec5_323_svar2_lr e(chi2_oid)

* pages 331-335: Blanchard-Quah (exrates)
import delimited using "$csv/exrates.csv", clear asdouble
gen t = _n
tsset t
gen double logex = ln(ex_canada)
gen double logr = logex - ln(ppi_canada) + ln(ppi_us)
gen double dlogr = D.logr
gen double dlogex = D.logex
regress dlogr L.logr L.dlogr
pex sec5_331_adf_r
regress dlogex L.logex L.dlogex
pex sec5_331_adf_ex
varsoc dlogr dlogex, maxlag(4)
pvarsoc sec5_331_varsoc 4
var dlogr dlogex, lags(1/3)
pvar sec5_331_var3
local T = e(N)
local ld3 = ln(e(detsig_ml))
var dlogr dlogex if t >= 5, lags(1)
pvar sec5_331_var1
local ld1 = ln(e(detsig_ml))
pnum sec5_331_ic logdet3 `ld3' logdet1 `ld1' aic3 `T'*`ld3'+28 sbc3 `T'*`ld3'+14*ln(`T') aic1 `T'*`ld1'+12 sbc1 `T'*`ld1'+6*ln(`T')
psc sec5_331_lr (`T'-7)*(`ld1'-`ld3')
matrix C = (.,0 \ .,.)
svar dlogr dlogex, lags(1/3) lreq(C)
psvar sec5_331_bq C C
matrix BI = e(B)
pnum sec5_331_bq_impact b11 BI[1,1] b12 BI[1,2] b21 BI[2,1] b22 BI[2,2]

parity_close
