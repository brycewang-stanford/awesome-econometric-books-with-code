* Regression Analysis of Count Data (2nd ed.), Chapter 11 -- Stata reference
* run of racd11.do. Left out: the series-expansion models fitted with ml
* (NB2 times a squared polynomial, NB2P1, and the Poisson polynomial models
* PP1-PP3), the finite mixture of NB2 (fmm with negbin2 components), the
* nonparametric regressions of racd11p2.do and the R np package, and the
* tabulations and graphs.
clear all
do racd_setup.do
parity_open ch11

use "$racd/racd09data", clear
generate double LOGRandD = ln(exp(LOGR)+exp(LOGR1)+exp(LOGR2)+exp(LOGR3)+exp(LOGR4)+exp(LOGR5))
keep if YEAR==5
global XLIST LOGRandD LOGK SCISECT
psum sec11_3_summ PAT $XLIST
local cuts 0 1 2 5 10 20 50 100 300 500
foreach c of local cuts {
    generate yle`c' = PAT <= `c'
}
poisson PAT $XLIST, vce(robust)
pex sec11_3_poisson
psc sec11_3_poisson_ll e(ll)
foreach c of local cuts {
    local top = cond(`c' == 500, 1000, `c')
    if `c' == 0 predict double ple`c', pr(0)
    else predict double ple`c', pr(0,`top')
}
nbreg PAT, vce(robust)
pnz sec11_3_nb_int
foreach c of local cuts {
    local top = cond(`c' == 500, 1000, `c')
    if `c' == 0 predict double nbintle`c', pr(0)
    else predict double nbintle`c', pr(0,`top')
}
nbreg PAT $XLIST, vce(robust)
pnz sec11_3_nb2
psc sec11_3_nb2_ll e(ll)
foreach c of local cuts {
    local top = cond(`c' == 500, 1000, `c')
    if `c' == 0 predict double nble`c', pr(0)
    else predict double nble`c', pr(0,`top')
}
* Table 11.2: actual and fitted cumulative frequencies
pmeans sec11_3_cum_actual yle*
pmeans sec11_3_cum_poisson ple*
pmeans sec11_3_cum_nb_int nbintle*
pmeans sec11_3_cum_nb2 nble*

* R-squared measures of the NB2 fit
predict double yhat, n
correlate yhat PAT
psc sec11_3_r2_corr r(rho)^2
quietly summarize PAT
scalar ymean = r(mean)
generate double ycross = (PAT-ymean)*(yhat-ymean)
generate double ylessybarsq = (PAT-ymean)^2
generate double yhatlessybarsq = (yhat-ymean)^2
quietly summarize ycross
scalar Rnumerator = r(sum)
quietly summarize ylessybarsq
scalar Rdenominator1 = r(sum)
quietly summarize yhatlessybarsq
scalar Rdenominator2 = r(sum)
psc sec11_3_r2_liracine Rnumerator^2 / (Rdenominator1*Rdenominator2)

* Modal prediction of the NB2 and how often it is right
predict double nbfit0, pr(0)
generate mode = 0
forvalues i = 1/600 {
   predict double nbfit1, pr(`i')
   quietly replace mode = `i' if nbfit1 > nbfit0
   quietly replace nbfit0 = nbfit1
   drop nbfit1
}
recode mode (0=0) (1=1) (2/5=2) (6/20=6) (21/50=31) (51/100=51) ///
 (101/200=101) (201/300=201) (301/600=301), gen(modegrouped)
recode PAT (0=0) (1=1) (2/5=2) (6/20=6) (21/50=31) (51/100=51) ///
  (101/200=101) (201/300=201) (301/600=301), gen(PATgrouped)
count if PAT == mode
psc sec11_3_mode_hits r(N)
count if PATgrouped == modegrouped
psc sec11_3_mode_hits_grouped r(N)
summarize mode
psc sec11_3_mode_mean r(mean)

parity_close
