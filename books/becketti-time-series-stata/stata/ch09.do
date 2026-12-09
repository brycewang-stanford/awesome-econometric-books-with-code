* Becketti, Introduction to Time Series Using Stata (rev. ed.), Chapter 9 --
* nonstationary series: coint-1.do ... coint-4.do. The simulated draws are
* NumPy draws written by ch09_cointegration.py (run it first).
clear all
do bk_setup.do
parity_open ch09
capture erase ch09_irf.irf

* free elements of the cointegrating vectors: _ceK_var
capture program drop pbeta
program define pbeta
    args id
    tempname b V
    matrix `b' = e(beta)
    matrix `V' = e(V_beta)
    local eqs : coleq `b'
    local nms : colnames `b'
    forvalues j = 1/`=colsof(`b')' {
        local e : word `j' of `eqs'
        local n : word `j' of `nms'
        if substr("`e'",1,3) == "_ce" & `V'[`j',`j'] > 0 & !missing(`V'[`j',`j']) {
            file write pfile "`id',`e'_`n'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
        }
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* one equation of e(b) without the term fixed by a constraint
capture program drop pexskip
program define pexskip
    args id eq skip
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    forvalues j = 1/`=colsof(`b')' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if "`e'" != "`eq'" | "`nm'" == "`skip'" continue
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* vecnorm: chi2 and p of each test, then the skewness and kurtosis values
capture program drop pvecnorm
program define pvecnorm
    args id
    matrix J = r(jb)
    matrix S = r(skewness)
    matrix K = r(kurtosis)
    local rn : rownames J
    local k = 0
    foreach r of local rn {
        local ++k
        pnum `id' jarque-bera_`r'_chi2 J[`k',1] jarque-bera_`r'_p J[`k',3]
    }
    local k = 0
    foreach r of local rn {
        local ++k
        pnum `id' skewness_`r'_chi2 S[`k',2] skewness_`r'_p S[`k',4]
    }
    local k = 0
    foreach r of local rn {
        local ++k
        pnum `id' kurtosis_`r'_chi2 K[`k',2] kurtosis_`r'_p K[`k',4]
    }
    forvalues k = 1/3 {
        local r : word `k' of `rn'
        pnum `id' skewness_`r' S[`k',1]
    }
    forvalues k = 1/3 {
        local r : word `k' of `rn'
        pnum `id' kurtosis_`r' K[`k',1]
    }
end

capture program drop psoc
program define psoc
    args id
    matrix S = r(stats)
    forvalues r = 1/`=rowsof(S)' {
        local lag = S[`r',1]
        pnum `id' LL_`lag' S[`r',2]
        if `lag' > 0 pnum `id' LR_`lag' S[`r',3] p_`lag' S[`r',5]
        pnum `id' FPE_`lag' S[`r',6] AIC_`lag' S[`r',7] HQIC_`lag' S[`r',8] SBIC_`lag' S[`r',9]
    }
end

* 9.1  coint-1.do
use "$ITSUS_DATA/quarterly", clear
tsset
generate lgdp = log(gdp2005)
dfuller lgdp, lags(4) reg
pnum sec9_1_dfuller Zt r(Zt) p r(p) N r(N)
regress D.lgdp L.lgdp L(1/4)D.lgdp
pex sec9_1_reg
dfuller lgdp, lags(4) drift
pnum sec9_1_drift Zt r(Zt) p r(p)
dfgls lgdp, maxlag(4) notrend
matrix R = r(results)
psc sec9_1_dfgls_max R[1,5]
forvalues i = 2/4 {
    pnum sec9_1_dfgls k`=R[`i',1]' R[`i',5]
}
pperron lgdp
pnum sec9_1_pperron Zrho r(Zrho) Zt r(Zt) p r(pval) lags r(lags)

import delimited using "$sim/coint1.csv", clear asdouble
tsset n, generic
generate rw = e in f
replace rw = rw[_n-1] + e in 2/l
generate ar = e in f
replace ar = 0.9*L.ar + e in 2/l
generate aralt = e in f
replace aralt = 0.999*L.aralt + e in 2/l
foreach v in rw ar aralt {
    dfuller `v', noconstant
    local Zt = r(Zt)
    dfgls `v', maxlag(0) notrend
    pnum sec9_1_`v' Zt `Zt' dfgls r(dft0)
    pperron `v', noconstant
    pnum sec9_1_`v' pp_Zrho r(Zrho) pp_Zt r(Zt)
}
correlate rw ar
local r1 = r(rho)
correlate rw aralt
pnum sec9_1_corr ar `r1' aralt r(rho)

* 9.2  coint-2.do, coint-3.do: unit roots, lag length, rank
use "$ITSUS_DATA/conwages", clear
tsset
correlate conwgdc conwgmd conwgva
matrix C = r(C)
pnum sec9_2_corr conwgdc_conwgmd C[1,2] conwgdc_conwgva C[1,3] conwgmd_conwgva C[2,3]
tempfile raw
save `raw'
foreach tag in idx pc {
    use `raw', clear
    if "`tag'" == "idx" {
        generate dcwage = 100 * conwgdc/conwgdc[1]
        generate mdwage = 100 * conwgmd/conwgmd[1]
        generate vawage = 100 * conwgva/conwgva[1]
    }
    else {
        generate dcwage = 1000 * conwgdc/lfdcs
        generate mdwage = 1000 * conwgmd/lfmds
        generate vawage = 1000 * conwgva/lfvas
    }
    tempfile `tag'
    save ``tag''
    dfgls vawage
    matrix R = r(results)
    psc sec9_2_`tag'_dfgls_max R[1,5]
    dfuller vawage, trend lags(4)
    pnum sec9_2_`tag'_dfuller Zt r(Zt) p r(p)
    varsoc dcwage mdwage vawage
    psoc sec9_2_`tag'_varsoc4
    varsoc dcwage mdwage vawage, maxlag(8)
    psoc sec9_2_`tag'_varsoc8
    vecrank dcwage mdwage vawage
    matrix T = e(trace)
    pnum sec9_2_`tag'_vecrank_default trace0 T[1,1] trace1 T[1,2] trace2 T[1,3]
    foreach trend in trend rtrend constant rconstant none {
        forvalues p = 1/3 {
            vecrank dcwage mdwage vawage, max ic lags(`p') trend(`trend')
            matrix T = e(trace)
            matrix M = e(max)
            matrix L = e(lambda)
            pnum sec9_2_`tag'_`trend'`p' trace0 T[1,1] trace1 T[1,2] trace2 T[1,3]
            pnum sec9_2_`tag'_`trend'`p' max0 M[1,1] max1 M[1,2] max2 M[1,3]
            pnum sec9_2_`tag'_`trend'`p' lambda1 L[1,1] lambda2 L[1,2] lambda3 L[1,3]
            matrix LL = e(ll)
            matrix SB = e(sbic)
            matrix HQ = e(hqic)
            matrix AI = e(aic)
            forvalues r = 0/3 {
                pnum sec9_2_`tag'_`trend'_ic ll`r'_p`p' LL[1,`r'+1] sbic`r'_p`p' SB[1,`r'+1] hqic`r'_p`p' HQ[1,`r'+1] aic`r'_p`p' AI[1,`r'+1]
            }
        }
    }
}

* 9.3  the VECMs
foreach tag in idx pc {
    use ``tag'', clear
    vec dcwage mdwage vawage, rank(2) lags(3) trend(trend)
    estimates store trend3
    foreach e in dcwage mdwage vawage {
        pex sec9_3_`tag'_trend3_`e', eq(D_`e')
    }
    pbeta sec9_3_`tag'_trend3_beta
    local ll_trend3 = e(ll)
    test [D_dcwage]_trend [D_mdwage]_trend [D_vawage]_trend
    pnum sec9_3_`tag'_test_trend chi2 r(chi2) p r(p)
    if "`tag'" == "idx" {
        test [D_dcwage]_cons [D_mdwage]_cons [D_vawage]_cons
        pnum sec9_3_idx_test_cons chi2 r(chi2) p r(p)
        test [D_dcwage]_trend [D_mdwage]_trend [D_vawage]_trend [D_dcwage]_cons [D_mdwage]_cons [D_vawage]_cons
        pnum sec9_3_idx_test_both chi2 r(chi2) p r(p)
    }
    foreach trend in rtrend constant rconstant none {
        vec dcwage mdwage vawage, rank(2) lags(3) trend(`trend')
        estimates store `trend'3
        local ll_`trend'3 = e(ll)
        if "`tag'" == "idx" & "`trend'" == "rtrend" {
            veclmar
            matrix L = r(lm)
            forvalues i = 1/2 {
                pnum sec9_4_veclmar_rtrend3 chi2_`i' L[`i',2] p_`i' L[`i',4]
            }
            foreach e in dcwage mdwage vawage {
                pex sec9_3_idx_rtrend3_`e', eq(D_`e')
            }
            pbeta sec9_3_idx_rtrend3_beta
        }
    }
    if "`tag'" == "idx" {
        vec dcwage mdwage vawage if date>=tq(1990:4), rank(2) lags(2) trend(rconstant)
        estimates store rconstant2
        local ll_rconstant2 = e(ll)
        vec dcwage mdwage vawage if date>=tq(1990:4), rank(2) lags(1) trend(rconstant)
        estimates store rconstant1
        local ll_rconstant1 = e(ll)
        foreach e in dcwage mdwage vawage {
            pex sec9_3_idx_final_`e', eq(D_`e')
        }
        pbeta sec9_3_idx_final_beta
        pnum sec9_3_idx_ll trend3 `ll_trend3' rtrend3 `ll_rtrend3' constant3 `ll_constant3' rconstant3 `ll_rconstant3'
        pnum sec9_3_idx_ll none3 `ll_none3' rconstant2 `ll_rconstant2' rconstant1 `ll_rconstant1'
        foreach pr in "trend3 rtrend3" "rtrend3 constant3" "constant3 rconstant3" "rtrend3 rconstant3" "rconstant3 none3" "rconstant3 rconstant2" "rconstant2 rconstant1" "rtrend3 rconstant1" {
            local a : word 1 of `pr'
            local b : word 2 of `pr'
            lrtest `a' `b'
            pnum sec9_3_idx_lr_`a'_`b' chi2 r(chi2) df r(df) p r(p)
        }
    }
    else {
        vec dcwage mdwage vawage in 4/l, rank(2) lags(2) trend(none)
        estimates store none2
        pnum sec9_3_pc_ll trend3 `ll_trend3' rtrend3 `ll_rtrend3' constant3 `ll_constant3' rconstant3 `ll_rconstant3'
        pnum sec9_3_pc_ll none3 `ll_none3' none2 e(ll)
        foreach pr in "trend3 rtrend3" "rtrend3 constant3" "constant3 rconstant3" "rconstant3 none3" "none3 none2" {
            local a : word 1 of `pr'
            local b : word 2 of `pr'
            lrtest `a' `b'
            pnum sec9_3_pc_lr_`a'_`b' chi2 r(chi2) df r(df) p r(p)
        }
        * the constrained final model of coint-3.do
        constraint 1 [D_dcwage]L1._ce2=0
        constraint 2 [D_mdwage]L1._ce1=0
        vec dcwage mdwage vawage, rank(2) lags(3) trend(none) aconstraints(1/2)
        matrix Bt = e(beta)
        pnum sec9_3_pc_aconst ll e(ll) a_D_dcwage1 _b[D_dcwage:L._ce1] a_D_mdwage2 _b[D_mdwage:L._ce2] a_D_vawage1 _b[D_vawage:L._ce1] a_D_vawage2 _b[D_vawage:L._ce2]
        foreach k in 1 2 {
            pnum sec9_3_pc_aconst b`k'_dcwage Bt[1,"_ce`k':dcwage"] b`k'_mdwage Bt[1,"_ce`k':mdwage"] b`k'_vawage Bt[1,"_ce`k':vawage"]
        }
        constraint 3 [_ce1]dcwage=1
        constraint 4 [_ce1]mdwage=0
        constraint 5 [_ce2]dcwage=0
        constraint 6 [_ce2]mdwage=1
        vec dcwage mdwage vawage, rank(2) lags(3) trend(none) aconstraints(1/2) bconstraints(3/6)
        pexskip sec9_3_pc_final_dcwage D_dcwage L._ce2
        pexskip sec9_3_pc_final_mdwage D_mdwage L._ce1
        pexskip sec9_3_pc_final_vawage D_vawage none
        pbeta sec9_3_pc_final_beta
        local p = chi2tail(e(df_lr), e(chi2_res))
        pnum sec9_3_pc_final_lr chi2 e(chi2_res) df e(df_lr) p `p' ll e(ll)
        * 9.4 on this model: checks, IRFs and forecasts
        vecstable
        matrix M = r(Modulus)
        forvalues i = 1/`=colsof(M)' {
            pnum sec9_4_pc_vecstable mod`i' M[1,`i']
        }
        veclmar
        matrix L = r(lm)
        forvalues i = 1/2 {
            pnum sec9_4_pc_veclmar chi2_`i' L[`i',2] p_`i' L[`i',4]
        }
        vecnorm
        pvecnorm sec9_4_pc_vecnorm
        capture erase ch09_irfpc.irf
        irf create pcfinal, set(ch09_irfpc) step(20)
        preserve
        use ch09_irfpc.irf, clear
        sort impulse response step
        forvalues i = 1/`=_N' {
            local s = step[`i']
            if inlist(`s', 1, 2, 4, 8, 12, 20) {
                pnum sec9_4_pc_oirf_`=impulse[`i']'_`=response[`i']' s`s' oirf[`i']
            }
        }
        restore
        capture erase ch09_irfpc.irf
        fcast compute O_, step(8)
        local T = _N - 8
        foreach e in dcwage mdwage vawage {
            forvalues h = 1/8 {
                pnum sec9_4_pc_fcast `e'_`h' O_`e'[`T'+`h']
            }
        }
        foreach e in dcwage mdwage vawage {
            forvalues h = 1/8 {
                pnum sec9_4_pc_fcast_se `e'_`h' O_`e'_se[`T'+`h']
            }
        }
        drop O_*
        constraint drop _all
    }
}

* 9.4  checking the final model of coint-2.do
use `idx', clear
vec dcwage mdwage vawage if date>=tq(1990:4), rank(2) lags(1) trend(rconstant)
vecstable
matrix M = r(Modulus)
forvalues i = 1/`=colsof(M)' {
    pnum sec9_4_vecstable mod`i' M[1,`i']
}
veclmar
matrix L = r(lm)
forvalues i = 1/2 {
    pnum sec9_4_veclmar chi2_`i' L[`i',2] p_`i' L[`i',4]
}
vecnorm
pvecnorm sec9_4_vecnorm
predict ce1, ce equation(_ce1)
predict ce2, ce equation(_ce2)
foreach v in ce1 ce2 {
    quietly summarize `v'
    pnum sec9_4_ce _`v'_mean r(mean) _`v'_std r(sd) _`v'_min r(min) _`v'_max r(max)
}
irf create wages, set(ch09_irf) step(20)
preserve
use ch09_irf.irf, clear
sort impulse response step
forvalues i = 1/`=_N' {
    local s = step[`i']
    if inlist(`s', 1, 2, 4, 8, 12, 20) {
        pnum sec9_4_oirf_`=impulse[`i']'_`=response[`i']' s`s' oirf[`i']
    }
}
restore
fcast compute O_, step(8)
foreach e in dcwage mdwage vawage {
    forvalues h = 1/8 {
        pnum sec9_4_fcast `e'_`h' O_`e'[85+`h']
    }
}
foreach e in dcwage mdwage vawage {
    forvalues h = 1/8 {
        pnum sec9_4_fcast_se `e'_`h' O_`e'_se[85+`h']
    }
}
pnum sec9_4_growth dc4 100*((O_dcwage[89]/dcwage[85])-1) dc8 100*((O_dcwage[93]/dcwage[85])-1)
pnum sec9_4_growth md8 100*((O_mdwage[93]/mdwage[85])-1) va8 100*((O_vawage[93]/vawage[85])-1)
fcast compute w_, step(32) dynamic(tq(2006:1))
fcast compute W_, step(16) dynamic(tq(2010:1))
local t0 = tq(2006:1)
local t1 = tq(2010:1)
foreach e in dcwage mdwage vawage {
    foreach h in 1 4 8 16 32 {
        quietly summarize w_`e' if date == `t0' + `h' - 1
        pnum sec9_4_dyn_w `e'_`h' r(mean)
    }
}
foreach e in dcwage mdwage vawage {
    foreach h in 1 4 8 16 {
        quietly summarize W_`e' if date == `t1' + `h' - 1
        pnum sec9_4_dyn_W `e'_`h' r(mean)
    }
}

* 9.5  coint-4.do
import delimited using "$sim/coint4.csv", clear asdouble
generate rw1 = e1 in f
replace rw1 = rw1[_n-1] + e1 in 2/l
generate rw2 = e2 in f
replace rw2 = rw2[_n-1] + e2 in 2/l
regress rw1 rw2
pex sec9_5_spurious

capture erase ch09_irf.irf
parity_close
