* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 8 --
* vector autoregressions: var-1.do ... var-9.do and fig95.do. varbench and
* the constrained SVAR on the quarters after 2002q1 (its constrained VAR
* does not converge) are not run.
clear all
do bk_setup.do
parity_open ch08
capture erase ch08_irf.irf

capture program drop pvareq
program define pvareq
    args id eq
    pex `id', eq(`eq')
end

* free elements of an svar: a_i_j, b_i_j, c_i_j with nonzero variance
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

capture program drop pgranger
program define pgranger
    args id
    matrix G = r(gstats)
    local rn : rownames G
    local re : roweq G
    local k = 0
    foreach r of local rn {
        local ++k
        local q : word `k' of `re'
        local key `q'_`r'
        pnum `id' chi2_`key' G[`k',1] p_`key' G[`k',3]
    }
end

* FEVD (and, optionally, OIRF with se) from an irf file
capture program drop pirf
program define pirf
    args file irfname tag fevdsteps
    preserve
    use `file', clear
    keep if irfname == "`irfname'"
    sort impulse response step
    forvalues i = 1/`=_N' {
        local s = step[`i']
        local imp = impulse[`i']
        local res = response[`i']
        if "`tag'" != "" & `s' >= 1 {
            file write pfile "sec8_4_`tag'_`imp'_`res',s`s'," %21.0g (oirf[`i']) "," %21.0g (stdoirf[`i']) _n
        }
        if strpos(" `fevdsteps' ", " `s' ") {
            pnum `5' `imp'_`res'_`s' fevd[`i']
        }
    }
    restore
end

* 8.1  var-1.do (Stock and Watson check)
use "$ITSUS_DATA/varexample", clear
tsset
preserve
keep if date<tq(2001q1)
var inflation unrate fedfunds, lags(1/4)
foreach e in inflation unrate fedfunds {
    pvareq sec8_1_sw_`e' `e'
}
vargranger
pgranger sec8_1_granger
irf create swvar, set(ch08_irf) step(24)
restore
pirf ch08_irf.irf swvar "" "4 8 12 24" sec8_1_fevd

* 8.2  var-2.do
foreach x in fedfunds inflation unrate {
    quietly summarize `x' if date<=tq(2002q1)
    pnum sec8_2_mean_in `x'_mean r(mean) `x'_std r(sd)
    quietly summarize `x' if date>tq(2002q1)
    pnum sec8_2_mean_out `x'_mean r(mean) `x'_std r(sd)
}
varsoc inflation unrate fedfunds if date<=tq(2002q1), maxlag(12)
matrix S = r(stats)
forvalues r = 1/13 {
    local lag = S[`r',1]
    pnum sec8_2_varsoc LL_`lag' S[`r',2]
    if `lag' > 0 pnum sec8_2_varsoc LR_`lag' S[`r',3] p_`lag' S[`r',5]
    pnum sec8_2_varsoc FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
}
varbasic inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) step(12) nograph
var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4)
foreach e in inflation unrate fedfunds {
    pvareq sec8_2_var_`e' `e'
}
pnum sec8_2_stats ll e(ll) aic e(aic) hqic e(hqic) sbic e(sbic) fpe e(fpe) detsig e(detsig_ml)
varstable
matrix M = r(Modulus)
forvalues i = 1/12 {
    pnum sec8_2_varstable mod`i' M[1,`i']
}
varlmar
matrix L = r(lm)
forvalues i = 1/2 {
    pnum sec8_2_varlmar chi2_`i' L[`i',2] p_`i' L[`i',4]
}
varnorm
matrix J = r(jb)
matrix SK = r(skewness)
matrix KU = r(kurtosis)
forvalues k = 1/4 {
    local e : word `k' of inflation unrate fedfunds ALL
    pnum sec8_2_varnorm chi2_jarque-bera_`e' J[`k',1] p_jarque-bera_`e' J[`k',3]
}
forvalues k = 1/4 {
    local e : word `k' of inflation unrate fedfunds ALL
    pnum sec8_2_varnorm chi2_skewness_`e' SK[`k',2] p_skewness_`e' SK[`k',4]
}
forvalues k = 1/4 {
    local e : word `k' of inflation unrate fedfunds ALL
    pnum sec8_2_varnorm chi2_kurtosis_`e' KU[`k',2] p_kurtosis_`e' KU[`k',4]
}
varwle
matrix C = r(chi2)
matrix P = r(p)
local k = 0
foreach e in inflation unrate fedfunds All {
    local ++k
    forvalues lag = 1/4 {
        pnum sec8_2_varwle chi2_`e'_`lag' C[`lag',`k'] p_`e'_`lag' P[`lag',`k']
    }
}
test [unrate] : L1.inflation L2.inflation L3.inflation L4.inflation
pnum sec8_2_test chi2 r(chi2) p r(p)
vargranger
pgranger sec8_2_granger

* 8.3  var-4.do, fig95.do
quietly var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4)
foreach e in inflation unrate fedfunds {
    predict f_`e', equation(`e')
    predict r_`e', equation(`e') residuals
    predict s_`e', equation(`e') stdp
    quietly summarize f_`e'
    pnum sec8_3_pred_`e' f_mean r(mean) f_sd r(sd)
    quietly summarize s_`e'
    pnum sec8_3_pred_`e' s_mean r(mean) s_max r(max)
    quietly summarize r_`e' if e(sample)
    pnum sec8_3_pred_`e' r_in_sd r(sd)
    quietly summarize r_`e' if date>tq(2002q1)
    pnum sec8_3_pred_`e' r_out_mean r(mean) r_out_sd r(sd)
    quietly correlate `e' f_`e' if date>tq(2002q1)
    pnum sec8_3_pred_`e' corr_out r(rho)
}
fcast compute F_, step(40)
fcast compute Z_, step(40) dynamic(tq(2000q3))
local t1 = tq(2002q2)
local z1 = tq(2000q3)
foreach e in inflation unrate fedfunds {
    foreach h in 1 2 4 8 20 40 {
        quietly summarize F_`e' if date == `t1' + `h' - 1
        pnum sec8_3_fcast `e'_`h' r(mean)
        quietly summarize F_`e'_se if date == `t1' + `h' - 1
        pnum sec8_3_fcast_se `e'_`h' r(mean)
        quietly summarize Z_`e' if date == `z1' + `h' - 1
        pnum sec8_3_dynamic `e'_`h' r(mean)
    }
}

* 8.4  var-5.do
quietly var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4)
irf create iuf, set(ch08_irf) step(20)
irf create fui, order(fedfunds unrate inflation) step(20)
pirf ch08_irf.irf iuf iuf "2 4 8 12 20" sec8_4_iuf_fevd
pirf ch08_irf.irf fui fui "2 4 8 12 20" sec8_4_fui_fevd

* 8.5  var-6.do, var-9.do
matrix A = [1,0,0\.,1,0\.,.,1]
matrix B = [.,0,0\0,.,0\0,0,.]
svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B)
psvar sec8_5_svar
psc sec8_5_svar_ll e(ll)
matrix A = [1,0,0\.,1,0\.,0,1]
svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B)
psvar sec8_5_overid
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum sec8_5_overid_lr chi2 e(chi2_oid) p `p' ll e(ll)
constraint 1 [fedfunds]L4.fedfunds = 0
constraint 2 [fedfunds]L3.unrate = 0
constraint 3 [fedfunds]L3.inflation = 0
svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) aeq(A) beq(B) varconst(1/3) var
psvar sec8_5_varconst
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum sec8_5_varconst_lr chi2 e(chi2_oid) p `p' ll e(ll)
quietly var fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) constraints(1/3) isure
pvareq sec8_5_varconst_fedfunds fedfunds
psc sec8_5_varconst_ll e(ll)
matrix C = [.,.\0,.]
svar fedfunds unrate if date<=tq(2002q1), lags(1 2 3 4) lreq(C) nolog
psvar sec8_5_lr2
matrix C = [.,0,0\0,.,0\.,0,.]
svar fedfunds unrate inflation if date<=tq(2002q1), lags(1 2 3 4) lreq(C) nolog
psvar sec8_5_lr3
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum sec8_5_lr3_test chi2 e(chi2_oid) p `p'

* 8.6  var-7.do
correlate inflation L10.inflation unrate L10.unrate if date<=tq(2002q1)
matrix R = r(C)
local nm inflation L10_inflation unrate L10_unrate
forvalues i = 1/3 {
    forvalues j = `=`i'+1'/4 {
        local a : word `i' of `nm'
        local b : word `j' of `nm'
        pnum sec8_6_corr `a'__`b' R[`i',`j']
    }
}
local c_all date<=tq(2002q1)
local c_early date<tq(1985q1)
local c_late date>=tq(1985q1) & date<=tq(2002q1)
local c_out date>tq(2002q1)
foreach pair in "unrate inflation" "inflation fedfunds" "unrate fedfunds" {
    local y : word 1 of `pair'
    local x : word 2 of `pair'
    foreach p in all early late out {
        capture drop xc
        xcorr `y' `x' if `c_`p'', lags(12) generate(xc)
        forvalues k = 0/24 {
            pnum sec8_6_`y'_`x'_`p' k`k' xc[`k'+1]
        }
    }
}

* 8.7  var-8.do
constraint drop _all
quietly var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4)
matrix A = [1,.,0\.,1,0\0,0,1]
constraint 1 [fedfunds]L.inflation  = 1.5/4
constraint 2 [fedfunds]L2.inflation = 1.5/4
constraint 3 [fedfunds]L3.inflation = 1.5/4
constraint 4 [fedfunds]L4.inflation = 1.5/4
constraint 5 [fedfunds]L.unrate  = -1.25/4
constraint 6 [fedfunds]L2.unrate = -1.25/4
constraint 7 [fedfunds]L3.unrate = -1.25/4
constraint 8 [fedfunds]L4.unrate = -1.25/4
quietly var inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) constraints(1/8) isure
foreach n in L.fedfunds L2.fedfunds L3.fedfunds L4.fedfunds _cons {
    local k = cond("`n'" == "L.fedfunds", "L1.fedfunds", "`n'")
    pnum sec8_7_rule_fedfunds b_`k' _b[fedfunds:`n'] se_`k' _se[fedfunds:`n']
}
local var_ll = e(ll)
* the SVAR likelihood has several local maxima: start from five points
* (A[2,1], A[1,2]) and keep the highest maximum (Stata refuses the start
* A = I as not identified)
local best = .
foreach s in "0 0" "0.5 0.5" "-0.5 0.5" "0.5 -0.5" "-0.5 -0.5" {
    local s1 : word 1 of `s'
    local s2 : word 2 of `s'
    matrix b1 = (1, `s1', 0, `s2', 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1)
    capture quietly svar inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) aeq(A) varconst(1/8) noislog from(b1, copy)
    if _rc {
        display "start (`s'): not identified at the start values"
        continue
    }
    display "start (`s'): log likelihood " %15.8f e(ll)
    if missing(`best') | e(ll) > `best' {
        local best = e(ll)
        local bs "`s'"
    }
}
local s1 : word 1 of `bs'
local s2 : word 2 of `bs'
matrix b1 = (1, `s1', 0, `s2', 1, 0, 0, 0, 1, 1, 0, 0, 0, 1, 0, 0, 0, 1)
svar inflation unrate fedfunds if date<=tq(2002q1), lags(1 2 3 4) aeq(A) varconst(1/8) noislog from(b1, copy)
psvar sec8_7_rule
local p = chi2tail(e(oid_df), e(chi2_oid))
pnum sec8_7_rule_lr chi2 e(chi2_oid) p `p' ll e(ll) var_ll `var_ll'
tssmooth ma umean = unrate, window(4 0 0)
tssmooth ma imean = inflation, window(4 0 0)
generate taylor = fedfunds - 1.5*imean + 1.25*umean
quietly summarize taylor
local N = r(N)
local mean = r(mean)
local sd = r(sd)
local first = .
forvalues i = 1/`=_N' {
    if missing(`first') & !missing(taylor[`i']) local first = taylor[`i']
}
pnum sec8_7_taylor mean `mean' sd `sd' first `first' N `N'
var inflation unrate taylor if date<=tq(2002q1), lags(1 2 3 4)
foreach e in inflation unrate taylor {
    pvareq sec8_7_gustavo_`e' `e'
}
var inflation unrate fedfunds if date<=tq(2002q1), exog(taylor) lags(1 2)
foreach e in inflation unrate fedfunds {
    pvareq sec8_7_g2_`e' `e'
}

capture erase ch08_irf.irf
parity_close
