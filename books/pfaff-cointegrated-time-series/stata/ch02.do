* Pfaff, Chapter 2 (listings 2-1 to 2-11): a simulated VAR(2) and two
* simulated SVARs. The series are NumPy draws written by ch02_var_svar.py.
* serial.test, arch.test, stability(type="fluctuation") and the instantaneous causality test
* have no StatsPAI counterpart and are not run.
clear all
do pf_setup.do
parity_open ch02
capture erase ch02_irf.irf

capture program drop psvar
program define psvar
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local eqs : coleq `b'
    local nms : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local e : word `j' of `eqs'
        local n : word `j' of `nms'
        local e = lower(subinstr("`e'", "/", "", .)) + "_`n'"
        if `V'[`j',`j'] > 0 & !missing(`V'[`j',`j']) {
            file write pfile "`id',`e'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* 2.1 the VAR(2) with a constant
import delimited using "$sim/ch02_var2.csv", clear asdouble
generate t = _n
tsset t
varsoc y1 y2, maxlag(3)
matrix S = r(stats)
forvalues r = 1/`=rowsof(S)' {
    local lag = S[`r',1]
    pnum ex2_1_varselect LL_`lag' S[`r',2]
    if `lag' > 0 pnum ex2_1_varselect LR_`lag' S[`r',3]
    pnum ex2_1_varselect FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}
var y1 y2, lags(1/2)
foreach x in y1 y2 {
    pex ex2_1_var2_`x', eq(`x')
}
varstable
matrix M = r(Modulus)
forvalues i = 1/4 {
    pnum ex2_1_roots mod`i' M[1,`i']
}

* 2.2 normality
varnorm, jbera skewness kurtosis
foreach m in jb skewness kurtosis {
    matrix N = r(`m')
    local tn = cond("`m'"=="jb","jarque-bera","`m'")
    local c = cond("`m'"=="jb", 1, colnumb(N, "chi2"))
    local i = 0
    foreach x in y1 y2 ALL {
        local ++i
        pnum ex2_2_norm chi2_`tn'_`x' N[`i',`c']
    }
}

* 2.2b OLS-CUSUM per equation
foreach x in y1 y2 {
    quietly regress `x' L(1/2).y1 L(1/2).y2
    estat sbcusum, ols
    pnum ex2_3_cusum_`x' stat r(cusum) N e(N)
}
var y1 y2, lags(1/2)

* 2.3 Granger causality
vargranger
matrix G = r(gstats)
local rn : rownames G
local re : roweq G
local k = 0
foreach r of local rn {
    local ++k
    local q : word `k' of `re'
    pnum ex2_4_granger chi2_`q'_`r' G[`k',1] p_`q'_`r' G[`k',3]
}

* 2.4 forecasts
fcast compute F_, step(25)
foreach e in y1 y2 {
    foreach h in 1 2 5 10 25 {
        pnum ex2_5_fcast `e'_`h' F_`e'[500+`h']
        pnum ex2_5_fcast_se `e'_`h' F_`e'_se[500+`h']
    }
}

* 2.5 impulse responses and FEVD
irf create var2, set(ch02_irf) step(10)
irf table irf, impulse(y1) response(y2) noci
irf table coirf, impulse(y2) response(y1) noci

var y1 y2, lags(1/2) small
test [y1]L.y2 [y1]L2.y2
pnum ex2_4_granger_F F r(F) p r(p) df2 r(df_r)

* 2.6 SVAR A-model
import delimited using "$sim/ch02_svarA.csv", clear asdouble
generate t = _n
tsset t
matrix A = (1,.\.,1)
matrix B = I(2)
* The default starting values stop at a poor local maximum (ll -1677.79,
* a_2_1 = a_1_2 = 1.65). The likelihood of this over-identified model has
* several maxima: start from a grid of off-diagonal values and keep the best.
local best = .
foreach a21 in -1 -0.5 0.5 1 {
    foreach a12 in -1 -0.5 0.5 1 {
        matrix S = (1,`a21',`a12',1,1,0,0,1)
        capture svar y1 y2, lags(1/2) noconstant aeq(A) beq(B) from(S, copy)
        if _rc == 0 & !missing(e(ll)) {
            display "start (`a21', `a12'): ll " %12.4f e(ll) "  a_2_1 " %8.4f _b[/A:2_1] "  a_1_2 " %8.4f _b[/A:1_2]
            if missing(`best') | e(ll) > `best' {
                local best = e(ll)
                estimates store svarA
            }
        }
    }
}
estimates restore svarA
svar
psvar ex2_8_svarA
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum ex2_8_svarA_lr ll e(ll) chi2 e(chi2_oid) p `p'
irf create svarA, set(ch02_irf) step(10)
irf table sirf, impulse(y1) response(y2) noci

* 2.7 SVAR B-model
import delimited using "$sim/ch02_svarB.csv", clear asdouble
generate t = _n
tsset t
matrix A = I(2)
matrix B = (1,0\.,1)
svar y1 y2, lags(1/2) noconstant aeq(A) beq(B)
psvar ex2_9_svarB
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum ex2_9_svarB_lr ll e(ll) chi2 e(chi2_oid) p `p'
irf create svarB, set(ch02_irf) step(5)
irf table sfevd, noci

* export the irf file
use ch02_irf.irf, clear
sort irfname impulse response step
forvalues i = 1/`=_N' {
    local n = irfname[`i']
    local s = step[`i']
    local imp = impulse[`i']
    local res = response[`i']
    local sh = cond("`imp'"=="y1","shock1","shock2")
    if "`n'" == "var2" {
        if "`imp'"=="y1" & "`res'"=="y2" pnum ex2_6_irf s`s' irf[`i']
        if "`imp'"=="y2" & "`res'"=="y1" pnum ex2_6_coirf s`s' coirf[`i']
        if inlist(`s', 1, 2, 5, 10) pnum ex2_7_fevd `imp'_`res'_`s' fevd[`i']
    }
    if "`n'" == "svarA" & "`imp'"=="y1" & "`res'"=="y2" pnum ex2_10_sirf s`s' sirf[`i']
    if "`n'" == "svarB" & `s' >= 1 pnum ex2_11_sfevd `sh'_`res'_`s' sfevd[`i']
}
erase ch02_irf.irf
parity_close
