* Hardin and Hilbe (2018), Chapter 9 -- the binomial-logit family (logit.do).
clear all
do hh_setup.do
parity_open ch09

* 9.4.1 logistic coefficients: the heart data
use "$hh/heart01", clear
glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) nolog $tight
pglm ex9_4_1
* 9.4.2 odds ratios by IRLS
glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) eform irls nolog $irtight
pglm ex9_4_2
logistic death anterior hcabg kk2 kk3 kk4 age2-age4, nolog
pex ex9_4_2_logistic
estat classification
pnum ex9_4_2_class sensitivity r(P_p1) specificity r(P_n0) correct r(P_corr)
lroc, nograph
psc ex9_4_2_roc r(area)

* 9.5 GOF statistics: Hosmer-Lemeshow with 10 groups
estat gof, group(10)
pnum ex9_5_hl chi2 r(chi2) df r(df)

* 9.7 interpretation: the odds ratio of anterior from predicted probabilities
quietly glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) eform irls nolog $irtight
predict double p
replace anterior=anterior+1
predict double p1
generate double or=(p1/(1-p1))/(p/(1-p))
summarize or
psc ex9_7_or r(mean)
replace anterior=anterior-1
quietly logistic death anterior hcabg kk2 kk3 kk4 age2-age4, nolog
psc ex9_7_atkinson sqrt((_b[anterior]/_se[anterior]-2)/(2*abs(e(ll_0))))

* 9.6 grouped data: Warsaw menarche data
use "$hh/warsaw", clear
generate proportion = menarche/total
glm proportion age, $tight
pglm ex9_6_linear
glm menarche age, family(binomial total) $tight
pglm ex9_6_grouped, noll

* 9.6 grouped data: the EEC survey (union membership)
use "$hh/eec", clear
glm yes consnot schoolmin unionnone classwork, family(binomial total) $tight
pglm ex9_6_eec, noll
glm yes consnot schoolmin unionnone classwork consnot#classwork, family(binomial total) $tight
pglm ex9_6_eec_int, noll

parity_close
