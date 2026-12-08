* Regression Analysis of Count Data (2nd ed.), Chapter 4 -- Stata reference
* run of racd04.do, section 4.8.8 (patents 1979). Left out: the finite
* mixtures of negative binomials, Figure 4.1 and the simulated mixture.
clear all
do racd_setup.do
parity_open ch04

use "$racd/racd09data", clear
generate double LOGRandD = ln(exp(LOGR)+exp(LOGR1)+exp(LOGR2)+exp(LOGR3)+exp(LOGR4)+exp(LOGR5))
keep if YEAR==5
global XLIST LOGRandD LOGK SCISECT
psum sec4_8_summ PAT $XLIST
foreach m in poisson nb1 nb2 {
    if "`m'" == "poisson" poisson PAT $XLIST, vce(robust)
    if "`m'" == "nb1" nbreg PAT $XLIST, dispersion(constant) vce(robust)
    if "`m'" == "nb2" nbreg PAT $XLIST, vce(robust)
    if "`m'" == "poisson" pex sec4_8_`m'
    else pnz sec4_8_`m'
    psc sec4_8_`m'_ll e(ll)
    quietly estat ic
    matrix S = r(S)
    psc sec4_8_`m'_aic S[1,5]
    psc sec4_8_`m'_bic S[1,6]
}

parity_close
