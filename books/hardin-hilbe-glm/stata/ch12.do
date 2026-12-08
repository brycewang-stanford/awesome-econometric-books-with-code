* Hardin and Hilbe (2018), Chapter 12 -- the Poisson family (poisson.do).
clear all
do hh_setup.do
parity_open ch12

* 12.3 Poisson regression: examples
use "$hh/medpar", clear
glm los hmo white type2 type3, family(poisson) eform nolog $tight
pglm ex12_3
glm los hmo white type2 type3, family(poisson) irls scale(x2) eform nolog $irtight
pglm ex12_3_x2
glm los hmo white type2 type3, family(poisson) cluster(provnum) eform nolog $tight
pglm ex12_3_cluster

use "$hh/doll", clear
glm deaths smokes a2-a5, family(poisson) exposure(pyears) eform nolog $tight
pglm ex12_3_doll
glm deaths smokes a2-a5, family(poisson) irls scale(x2) exposure(pyears) eform nolog $irtight
pglm ex12_3_doll_x2
generate sa12 = smokes*(a1+a2)
generate sa34 = smokes*(a3+a4)
generate sa5  = smokes*(a5)
glm deaths sa12 sa34 sa5 a2-a5, family(poisson) irls scale(x2) exposure(pyears) eform nolog $irtight
pglm ex12_3_doll_sa

* 12.4 testing overdispersion in the Poisson model
use "$hh/medpar", clear
glm los hmo white type2 type3, family(poisson) eform nolog $tight
predict double mu, mu
generate double z = ((los-mu)^2-los)/(mu*sqrt(2))
regress z
pex ex12_4_z
quietly summarize los if e(sample), meanonly
scalar nybar = r(sum)
generate double musq = mu*mu
quietly summarize musq, meanonly
scalar mu2 = r(sum)
scalar chival = (mu2-nybar)^2/(2*mu2)
psc ex12_4_lm chival

* 12.5 using the Poisson model for survival analysis
use "$hh/cancer", clear
glm died age i.drug, exposure(studytime) family(poisson) nolog $tight
pglm ex12_5
stset studytime, failure(died)
streg age i.drug, nohr distribution(exponential) nolog
pex ex12_5_streg

* 12.6 using offsets to compare models
glm died age i.drug, exposure(studytime) family(poisson) nolog $tight
test age=0, notest
test 2.drug=-1.5, accumulate
psc ex12_6_test r(chi2)
estimates store Unconstrained
generate double offvar = 0*age - 1.5*2.drug + log(studytime)
glm died 3.drug, offset(offvar) family(poisson) nolog $tight
pglm ex12_6_offset
lrtest Unconstrained
psc ex12_6_lr r(chi2)

parity_close
