* Microeconometrics Using Stata (2nd ed.), Chapter 7: instrumental-variables
* regression -- Stata reference run of mus207iv.do. The simulated data and the
* weak-instrument Monte Carlo draws come from mus_data.py (Stata's and NumPy's
* generators differ), so both programs fit the same samples. Needs ivreg2,
* ranktest, weakivtest, weakiv and jive (all on SSC).
clear all
do mus_setup.do
parity_open ch07

* 7.2  A simultaneous-equations model: corr(u1,u2) = 0.7, corr(x1,x2) = 0.3
import delimited using "$mus/sim_ch07_simeq.csv", clear asdouble
generate double u1 = e1
generate double u2 = 0.7*e1 + sqrt(1 - 0.7^2)*e2
generate double x1 = f1
generate double x2 = 0.3*f1 + sqrt(1 - 0.3^2)*f2
generate double y1 = (1/(1-.25))*(x1 + 1*(x2+u2) + u1)
generate double y2 = 0.25*y1 + 1*x2 + u2
psum sec7_2_summ y1 y2 x1 x2 u1 u2
regress y1 y2 x1, vce(robust)
pex sec7_2_ols
ivregress 2sls y1 (y2=x2) x1, vce(robust)
endoglast
pex sec7_2_iv
reg3 (y1 y2 x1) (y2 y1 x2)
pex sec7_2_reg3_y1, eq(y1)
pex sec7_2_reg3_y2, eq(y2)

* 7.4  IV example: drug expenditure and employer/union insurance
use "$mus/mus207mepspresdrugs", clear
global x2list totchr age female blhisp linc
psum sec7_4_summ ldrugexp hi_empunion $x2list
preserve
keep if linc < .
psum sec7_4_summ_iv ssiratio lowincome multlc firmsz
restore
ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
endoglast
pex sec7_4_iv
global ivmodel "ldrugexp (hi_empunion = ssiratio multlc) $x2list"
ivregress 2sls $ivmodel, vce(robust)
endoglast
pex sec7_4_2sls
ivregress gmm $ivmodel, wmatrix(robust)
endoglast
pex sec7_4_gmm_het
ivregress gmm $ivmodel, wmatrix(robust) igmm
endoglast
pex sec7_4_gmm_igmm
ivregress gmm $ivmodel, wmatrix(cluster age)
endoglast
pex sec7_4_gmm_clu
ivregress 2sls $ivmodel
endoglast
pex sec7_4_2sls_def
regress ldrugexp hi_empunion $x2list, vce(robust)
pex sec7_4_ols
ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
estat endogenous
psc sec7_4_endog_score r(r_score)
psc sec7_4_endog_regF r(regF)
qui ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list
estat endogenous
psc sec7_4_endog_durbin r(durbin)
psc sec7_4_endog_wu r(wu)
qui regress hi_empunion ssiratio $x2list
qui predict double v1hat, resid
regress ldrugexp hi_empunion $x2list v1hat, vce(robust)
pex sec7_4_cf
test v1hat
psc sec7_4_cf_test r(F)
qui ivregress gmm ldrugexp (hi_empunion = ssiratio multlc) $x2list, wmatrix(robust)
estat overid
psc sec7_4_overid_J r(HansenJ)
ivregress gmm ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, wmatrix(robust)
endoglast
pex sec7_4_gmm4
qui ivregress gmm ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, wmatrix(robust)
estat overid
psc sec7_4_overid4_J r(HansenJ)
ivregress liml ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
endoglast
pex sec7_4_liml
etregress ldrugexp $x2list, treat(hi_empunion = ssiratio $x2list) vce(robust)
pex sec7_4_etreg
pex sec7_4_etreg_treat, eq(hi_empunion)
psc sec7_4_etreg_rho e(rho)
psc sec7_4_etreg_sigma e(sigma)

* 7.5  Weak instruments: Monte Carlo, y2 = pi z + v, y1 = 2 y2 + u + 2v
* (written so that y1 = 2 pi z + u + 2 v as in the book), u = e + ecor v
capture program drop weakivone
program define weakivone, rclass
    * the outcomes are built once for all replications; only the fits use `in'
    syntax [in]
    quietly {
        regress y1 y2 `in'
        return scalar bols = _b[y2]
        return scalar seols = _se[y2]
        ivregress 2sls y1 (y2 = z) `in'
        return scalar biv = _b[y2]
        return scalar seiv = _se[y2]
        regress y2 z `in'
        return scalar Fiv = e(F)
    }
end
local d = 0
foreach design in "1000 0.1 0" "100 0.1 0" "100 0.5 0" "1000 0.1 0.5775" "100 0.1 0.5775" "100 0.5 0.5775" {
    local ++d
    tokenize `design'
    import delimited using "$mus/mc_ch07_weak`1'.csv", clear asdouble
    sort rep i
    generate double u = e + `3'*v
    generate double y2 = `2'*z + v
    generate double y1 = 2*`2'*z + (u + 2*v)
    mcrun weakivone, reps(1000) n(`1') stats(bols seols biv seiv Fiv)
    foreach v in bols seols biv seiv Fiv {
        summarize `v'
        file write pfile "sec7_5_d`d'_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
    }
}

* 7.6  Diagnostics and tests for weak instruments
use "$mus/mus207mepspresdrugs", clear
global x2list totchr age female blhisp linc
foreach z in ssiratio lowincome multlc firmsz {
    qui correlate hi_empunion `z' if linc < .
    psc sec7_6_corr_`z' r(rho)
}
qui ivregress 2sls ldrugexp (hi_empunion = ssiratio) $x2list, vce(robust)
estat firststage, forcenonrobust all
psc sec7_6_fs1_r2 r(singleresults)[1,1]
psc sec7_6_fs1_r2a r(singleresults)[1,2]
psc sec7_6_fs1_pr2 r(singleresults)[1,3]
psc sec7_6_fs1_robF r(singleresults)[1,4]
psc sec7_6_fs1_mineig r(mineig)
weakivtest
psc sec7_6_feff1 r(F_eff)
qui ivregress 2sls ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, vce(robust)
estat firststage, forcenonrobust
psc sec7_6_fs4_pr2 r(singleresults)[1,3]
psc sec7_6_fs4_robF r(singleresults)[1,4]
psc sec7_6_fs4_mineig r(mineig)
weakivtest
psc sec7_6_feff4 r(F_eff)
qui ivregress gmm ldrugexp (hi_empunion = ssiratio) $x2list
estat firststage, forcenonrobust all
psc sec7_6_fsg_robF r(singleresults)[1,4]
qui ivregress gmm ldrugexp (hi_empunion = ssiratio multlc) $x2list
weakivtest
psc sec7_6_feff_g2 r(F_eff)
qui ivregress gmm ldrugexp (hi_empunion = lowincome firmsz) $x2list
weakivtest
psc sec7_6_feff_g2b r(F_eff)
qui ivregress gmm ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, vce(robust)
weakivtest
psc sec7_6_feff_g4 r(F_eff)
clear mata
ivreg2 ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, robust first
endoglast
pex sec7_6_ivreg2
qui ivreg2 ldrugexp (hi_empunion = ssiratio lowincome multlc firmsz) $x2list, robust first
psc sec7_6_ivreg2_widstat e(widstat)
psc sec7_6_ivreg2_idstat e(idstat)
psc sec7_6_ivreg2_cdf e(cdf)
psc sec7_6_ivreg2_j e(j)
psc sec7_6_ivreg2_archi2 e(archi2)
regress ldrugexp hi_empunion $x2list, vce(robust)
pex sec7_6_ols0
local k = 0
foreach z in ssiratio lowincome multlc firmsz {
    local ++k
    clear mata
    ivreg2 ldrugexp (hi_empunion = `z') $x2list, robust
    psc sec7_6_inst`k'_widstat e(widstat)
    endoglast
    pex sec7_6_inst`k'
}
qui ivregress 2sls ldrugexp (hi_empunion = firmsz) $x2list, vce(robust)
qui weakivtest
psc sec7_6_feff_firmsz r(F_eff)

* 7.7  Inference robust to weak instruments: Anderson-Rubin by hand, weakiv
clear mata
use "$mus/mus207mepspresdrugs", clear
global x2list totchr age female blhisp linc
regress ldrugexp ssiratio firmsz $x2list, vce(robust)
pex sec7_7_ar_reg
test ssiratio firmsz
psc sec7_7_ar0 r(F)
qui generate double yfordiffbeta = ldrugexp - (-0.6)*hi_empunion
regress yfordiffbeta ssiratio firmsz $x2list, vce(robust)
test ssiratio firmsz
psc sec7_7_ar_m06 r(F)
qui regress ldrugexp $x2list
qui predict double resldrugexp, resid
qui regress ssiratio $x2list
qui predict double resssiratio, resid
qui regress firmsz $x2list
qui predict double resfirmsz, resid
regress resldrugexp resssiratio resfirmsz, vce(robust)
pex sec7_7_fwl
qui ivregress 2sls ldrugexp (hi_empunion = ssiratio firmsz) $x2list, vce(robust)
weakiv, null(0)
psc sec7_7_weakiv_ar e(ar_chi2)
psc sec7_7_weakiv_clr e(clr_stat)
psc sec7_7_weakiv_k e(k_chi2)
psc sec7_7_weakiv_j e(j_chi2)
psc sec7_7_weakiv_wald e(wald_chi2)

* 7.8  Other estimators of the over-identified model
global ivmodel "ldrugexp $x2list (hi_empunion = ssiratio lowincome multlc firmsz)"
ivregress 2sls $ivmodel, vce(robust)
endoglast
pex sec7_8_2sls
ivregress liml $ivmodel, vce(robust)
endoglast
pex sec7_8_liml
jive $ivmodel, robust
endoglast
pex sec7_8_jive
ivregress gmm $ivmodel, wmatrix(robust)
endoglast
pex sec7_8_gmm
clear mata
ivreg2 $ivmodel, gmm2s robust
endoglast
pex sec7_8_ivreg2_gmm2s

* 7.9  Three-stage least squares
reg3 (ldrugexp hi_empunion totchr age female blhisp linc) ///
     (hi_empunion ldrugexp totchr female blhisp ssiratio)
pex sec7_9_reg3_drug, eq(ldrugexp)
pex sec7_9_reg3_ins, eq(hi_empunion)

parity_close
