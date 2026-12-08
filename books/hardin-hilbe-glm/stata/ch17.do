* Hardin and Hilbe (2018), Chapter 17 -- quasi-likelihood (quasi.do).
clear all
do hh_setup.do
parity_open ch17

* 17.2 the accident data: a fractional logit, robust and Pearson-scaled
use "$hh/accident", clear
glm y i.site i.variety, family(binomial) link(logit) vce(robust) nolog $tight
pglm ex17_2_robust, noll
glm y i.site i.variety, family(binomial) link(logit) scale(x2) nolog $tight
pglm ex17_2_x2, noll

* 17.4 the Poisson and Gaussian IRLS fits the Tweedie fits reproduce
use "$hh/medpar", clear
glm los hmo white age, family(poisson) irls nolog $irtight
pglm ex17_4_poisson
glm los hmo white age, family(gaussian) irls nolog $irtight
pglm ex17_4_gaussian

parity_close
