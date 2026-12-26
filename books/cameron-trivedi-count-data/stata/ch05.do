* Regression Analysis of Count Data (2nd ed.), Chapter 5 -- Stata reference
* run of racd05.do. The hurdle Poisson (hplogit, not installed) is fitted as
* its two parts, logit and tpoisson. Left out: Anscombe, standardized and
* studentized residuals, countfit, the classification table and the graphs.
clear all
do racd_setup.do
parity_open ch05

use "$racd/racd05data", clear
global XLIST LEGLREST REALREST FINREST WHTKNGHT BIDPREM INSTHOLD SIZE SIZESQ REGULATN
psum sec5_2_summ NUMBIDS $XLIST
poisson NUMBIDS $XLIST, vce(robust)
pex sec5_2_poisson_rob
quietly glm NUMBIDS $XLIST, family(poisson)
psc sec5_2_phi e(dispers_p)
quietly poisson NUMBIDS $XLIST
predict double mu, n
generate double ystar = ((NUMBIDS - mu)^2 - NUMBIDS) / mu
regress ystar mu, noconstant
pex sec5_2_lm_nb2
regress ystar, vce(robust)
pex sec5_2_lm_nb1_rob
drop mu ystar

* Residuals
quietly glm NUMBIDS $XLIST, family(poisson)
predict double mu, mu
generate double raw = NUMBIDS - mu
predict double pear, pearson
predict double dev, deviance
generate double devadj = dev + 1/(6*sqrt(mu))
predict double hat, hat
psum sec5_2_resid pear dev devadj
quietly summarize raw
foreach s in sd min max {
    file write pfile "sec5_2_resid_raw,`s'," %21.0g (r(`s')) ",0" _n
}
quietly poisson NUMBIDS $XLIST, vce(robust)
scalar kreg = e(k)
scalar Nobs = e(N)
poisson NUMBIDS $XLIST if hat < 3*kreg/Nobs, vce(robust)
pex sec5_2_poisson_nooutliers

* 5.3.4 R-squared and goodness of fit
glm NUMBIDS $XLIST, family(poisson) vce(robust)
psc sec5_3_dev e(deviance)
psc sec5_3_pearson e(deviance_p)
scalar Devfitted = e(deviance)
scalar Pearsfitted = e(deviance_p)
quietly glm NUMBIDS, family(poisson) vce(robust)
psc sec5_3_r2_dev 1 - Devfitted/e(deviance)
psc sec5_3_r2_pears 1 - Pearsfitted/e(deviance_p)
capture drop mu
quietly poisson NUMBIDS $XLIST, vce(robust)
predict double mu, n
quietly correlate NUMBIDS mu
psc sec5_3_rho2 r(rho)^2
quietly regress NUMBIDS $XLIST
psc sec5_3_ols_r2 e(r2)
forvalues i = 0/4 {
   generate Dummy`i' = NUMBIDS==`i'
}
generate Dummy5 = NUMBIDS > 4
quietly poisson NUMBIDS $XLIST
forvalues i = 0/4 {
   predict double Predicted`i', pr(`i')
}
predict double Predicted5, pr(5,.)
forvalues i = 0/5 {
   generate double Difference`i' = Dummy`i' - Predicted`i'
}
generate double score = NUMBIDS - mu
foreach var of varlist $XLIST {
   generate double scorefor`var' = score*`var'
}
generate ones = 1
quietly regress ones Difference* score scorefor*, noconstant
psc sec5_3_cgof e(N)*e(r2)

* 5.4.2 AIC, BIC and Vuong
poisson NUMBIDS $XLIST
quietly estat ic
matrix S = r(S)
psc sec5_4_poisson_aic S[1,5]
psc sec5_4_poisson_bic S[1,6]
generate byte DNUMBIDS = NUMBIDS > 0
logit DNUMBIDS $XLIST
pex sec5_4_hurdle_logit
scalar ll1 = e(ll)
scalar k1 = e(k)
tpoisson NUMBIDS $XLIST if NUMBIDS > 0
pex sec5_4_hurdle_tpoisson
psc sec5_4_hurdle_ll ll1 + e(ll)
psc sec5_4_hurdle_aic -2*(ll1 + e(ll)) + 2*(k1 + e(k))
psc sec5_4_hurdle_bic -2*(ll1 + e(ll)) + ln(126)*(k1 + e(k))
* the inflation part runs off to infinity: continued from its own estimates until
* nothing changes (at the default tolerance the count part is 3e-5 (relative) short)
quietly zip NUMBIDS $XLIST, inflate($XLIST)
matrix bz = e(b)
zip NUMBIDS $XLIST, inflate($XLIST) from(bz) tolerance(1e-14) ltolerance(1e-16) nonrtolerance iterate(60)
pex sec5_4_zip
quietly estat ic
matrix S = r(S)
psc sec5_4_zip_aic S[1,5]
psc sec5_4_zip_bic S[1,6]
psc sec5_4_zip_ll e(ll)
zip NUMBIDS $XLIST, inflate($XLIST) forcevuong
psc sec5_4_vuong e(vuong)

parity_close
