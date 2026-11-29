* Principles of Econometrics (5th ed.), Chapter 10: endogenous regressors and
* moment-based estimation -- Stata reference run of chap10.do (Adkins and
* Hill). After each ivregress, estat runs first and endoglast then reposts
* e(b) in StatsPAI's order (exogenous, instrumented, constant) for pex.
clear all
do poe_setup.do
parity_open ch10

* Examples 10.1-10.2  OLS and IV for the return to education (Mroz)
use "$poe/mroz", clear
drop if lfp == 0
gen lwage = ln(wage)
gen exper2 = exper^2
reg lwage educ exper exper2
pex ex10_1
regress lwage educ
pex ex10_2_ols
correlate educ mothereduc
psc ex10_2_corr r(rho)
ivregress 2sls lwage (educ=mothereduc)
endoglast
pex ex10_2_iv
ivregress 2sls lwage (educ=mothereduc), small
endoglast
pex ex10_2_iv_small
ivregress 2sls lwage (educ=mothereduc), vce(robust) small
endoglast
pex ex10_2_iv_robust

* Example 10.3  Two-stage least squares by hand (wrong standard errors)
reg educ mothereduc
pex ex10_3_first
test mothereduc
psc ex10_3_f r(F)
predict educhat
reg lwage educhat
pex ex10_3_second

* Examples 10.4-10.5  Two instruments; adding experience
reg educ mothereduc fathereduc
test mothereduc fathereduc
psc ex10_4_f r(F)
reg educ mothereduc fathereduc, vce(robust)
test mothereduc fathereduc
psc ex10_4_f_robust r(F)
ivregress 2sls lwage (educ=mothereduc fathereduc), small
endoglast
pex ex10_4_iv
reg educ exper exper2 mothereduc fathereduc
pex ex10_5_first
ivregress 2sls lwage exper exper2 (educ=mothereduc fathereduc), small
estat firststage
matrix F = r(singleresults)
psc ex10_6_partial_r2 F[1,3]
psc ex10_6_f F[1,4]
estat overid
psc ex10_7_sargan r(sargan)
psc ex10_7_basmann r(basmann)
endoglast
pex ex10_5_iv
ivregress 2sls lwage exper exper2 (educ=mothereduc fathereduc), vce(robust) small
endoglast
pex ex10_5_iv_robust
quietly ivregress 2sls lwage exper exper2 (educ=mothereduc), small
estat firststage
matrix F = r(singleresults)
psc ex10_6_mom_f F[1,4]

* Example 10.7  The Hausman test by the control-function regression
reg educ exper exper2 mothereduc fathereduc
predict vhat, residuals
reg lwage exper exper2 educ vhat
pex ex10_7_cf
reg lwage exper exper2 educ vhat, vce(robust)
pex ex10_7_cf_robust
quietly ivregress 2sls lwage (educ=mothereduc fathereduc) exper exper2, small
predict ehat, residuals
reg ehat exper exper2 mothereduc fathereduc
psc ex10_7_nr2 e(N)*e(r2)

* Example 10.8  Labor supply of married women: instruments for mtr and educ
gen nwifeinc = (faminc-wage*hours)/1000
local k = 0
foreach spec in "(mtr = exper) educ kidsl6 nwifeinc" ///
    "(mtr = exper exper2 largecity) educ kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc) kidsl6 nwifeinc" ///
    "(mtr educ = mothereduc fathereduc exper) kidsl6 nwifeinc" {
    local ++k
    quietly ivregress 2sls hours `spec', small
    estat firststage
    psc ex10_8_iv`k'_mineig r(mineig)
    endoglast
    pex ex10_8_iv`k'
}
qui reg mtr exper educ kidsl6 nwifeinc
test exper
psc ex10_8_fs1_f r(F)
qui reg mtr exper exper2 largecity educ kidsl6 nwifeinc
test exper exper2 largecity
psc ex10_8_fs2_f r(F)
qui reg mtr mothereduc fathereduc exper kidsl6 nwifeinc
test mothereduc fathereduc exper
psc ex10_8_fs4_mtr_f r(F)
qui reg educ mothereduc fathereduc exper kidsl6 nwifeinc
test mothereduc fathereduc exper
psc ex10_8_fs4_educ_f r(F)

* Appendix 10 example: simulated data ch10.dta
use "$poe/ch10", clear
reg y x
pex ex10b_1_ols
foreach z in "z1" "z2" "z3" "z1 z2" {
    local nm = subinstr("`z'", " ", "", .)
    ivregress 2sls y (x = `z'), small
    endoglast
    pex ex10b_1_iv_`nm'
}
reg x z1 z2
test z1 z2
psc ex10b_1_f r(F)
predict vhat, residuals
reg y x vhat
pex ex10b_1_cf
quietly ivregress 2sls y (x=z1 z2), small
estat overid
psc ex10b_1_sargan2 r(sargan)
quietly ivregress 2sls y (x=z1 z2 z3), small
estat overid
psc ex10b_1_sargan3 r(sargan)

* Appendix 10F  Monte Carlo: pi = 0.1 (weak instruments), rho = 0.8
capture program drop ivone
program define ivone, rclass
    syntax [if] [in]
    marksample touse
    quietly {
        reg x z1 z2 z3 if `touse'
        return scalar rsq = e(r2)
        return scalar F = e(F)
        tempvar vhat
        predict double `vhat' if `touse', r
        reg y x if `touse'
        return scalar bols = _b[x]
        return scalar seols = _se[x]
        return scalar rols = abs((_b[x]-1)/_se[x]) > invttail(e(N)-2, .025)
        reg y x `vhat' if `touse'
        return scalar haus = abs(_b[`vhat']/_se[`vhat']) > invttail(e(N)-3, .025)
        ivregress 2sls y (x=z1 z2 z3) if `touse', small
        return scalar b2sls = _b[x]
        return scalar se2sls = _se[x]
        return scalar r2sls = abs((_b[x]-1)/_se[x]) > invttail(e(N)-2, .025)
    }
end
import delimited using "$poe/mc_ch10_iv.csv", clear asdouble
gen double e = a
gen double v = 0.8*a + sqrt(1 - 0.8^2)*b
gen double x = 0.1*z1 + 0.1*z2 + 0.1*z3 + v
gen double y = x + e
sort rep i
mcrun ivone, reps(1000) n(100) stats(rsq F bols seols rols haus b2sls se2sls r2sls)
gen mseols = (bols-1)^2
gen mse2sls = (b2sls-1)^2
foreach v in rsq F bols seols rols mseols haus b2sls se2sls r2sls mse2sls {
    summarize `v'
    file write pfile "ex10f_1_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
}
parity_close
