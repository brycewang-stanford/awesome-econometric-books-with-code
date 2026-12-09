* Microeconometrics Using Stata (2nd ed.), Chapter 16: nonlinear optimization
* methods -- Stata reference run of mus216opt.do. The Mata Newton-Raphson and
* gradient iterations, the collinearity and simulation checks, the lf1, lf2,
* d2 and gf0 evaluators and the Mata optimize() GMM are left out.
clear all
do mus_setup.do
parity_open ch16

use "$mus/mus210mepsdocvisyoung", clear
keep if year02 == 1

* 16.5  ml, method lf
program lfpois
    version 17
    args lnf theta1
    tempvar lnyfact mu
    local y "$ML_y1"
    generate double `lnyfact' = lnfactorial(`y')
    generate double `mu'      = exp(`theta1')
    qui replace `lnf'     = -`mu' + `y'*`theta1' - `lnyfact'
end
ml model lf lfpois (docvis = private chronic female income), vce(robust)
ml maximize, nolog
pex sec16_5_lfpois
ml model lf lfpois (docvis = private chronic female income), vce(cluster age)
ml maximize, nolog
pex sec16_5_lfpois_cl

program lfnb
    version 17
    args lnf theta1 a
    tempvar mu
    local y $ML_y1
    generate double `mu'  = exp(`theta1')
    qui replace `lnf' = lngamma(`y'+(1/`a')) - lngamma((1/`a'))    ///
               -  lnfactorial(`y') - (`y'+(1/`a'))*ln(1+`a'*`mu')  ///
               + `y'*ln(`a') + `y'*ln(`mu')
end
ml model lf lfnb (docvis = private chronic female income) (), vce(robust)
ml maximize, nolog
pnz sec16_5_lfnb

program lfnls
    version 17
    args lnf theta1
    local y "$ML_y1"
    qui replace `lnf' = -(`y'-exp(`theta1'))^2
end
ml model lf lfnls (docvis = private chronic female income), vce(robust)
* the sum of squares is flat near its minimum: Stata's default stops 5e-6
* short in the constant, so the convergence criterion is tightened
ml maximize, nolog nrtolerance(1e-12) ltolerance(1e-14) tolerance(1e-12)
pex sec16_5_lfnls

* 16.7  ml, method d0: default standard errors
program d0pois
    version 17
    args todo b lnf
    tempvar theta1
    mleval `theta1' = `b', eq(1)
    local y $ML_y1
    mlsum `lnf' = -exp(`theta1') + `y'*`theta1' - lnfactorial(`y')
end
ml model d0 d0pois (docvis = private chronic female income)
ml maximize, nolog
pex sec16_7_d0pois

parity_close
