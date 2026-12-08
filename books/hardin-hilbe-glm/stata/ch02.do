* Hardin and Hilbe (2018), Chapter 2 -- GLMs: using an offset (glm.do).
clear all
do hh_setup.do
parity_open ch02

use "$hh/medpar", clear
glm los hmo white type2 type3, family(poisson) link(log) nolog $tight
pglm ex2_4
test white=-.20
psc ex2_4_test r(chi2)
estimates store Unconstrained
generate offvar = -.20*white
glm los hmo type2 type3, family(poisson) link(log) offset(offvar) nolog $tight
pglm ex2_4_offset
lrtest Unconstrained
psc ex2_4_lr r(chi2)

parity_close
