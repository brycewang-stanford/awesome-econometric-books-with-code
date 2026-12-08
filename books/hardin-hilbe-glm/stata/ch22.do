* Hardin and Hilbe (2018), Chapter 22 -- data synthesis (syn.do).
* The synthetic data sets are drawn in Python (hhsim.py) and read from CSV.
clear all
do hh_setup.do
parity_open ch22

import delimited using "$sim/syn_gauss.csv", clear asdouble
glm yp x1 x2, nolog $tight
pglm ex22_2_gauss_yp, noll
glm ys x1 x2, nolog $tight
pglm ex22_2_gauss_ys, noll
import delimited using "$sim/syn_logit.csv", clear asdouble
glm yp x1, family(binomial) link(logit) nolog $tight
pglm ex22_2_logit
import delimited using "$sim/syn_probit.csv", clear asdouble
glm yp x1, family(binomial) link(probit) nolog $tight
pglm ex22_2_probit
import delimited using "$sim/syn_cloglog.csv", clear asdouble
glm yp x1, family(binomial) link(cloglog) nolog $tight
pglm ex22_2_cloglog
import delimited using "$sim/syn_loglink.csv", clear asdouble
glm y x1 x2, family(gaussian) link(log) nolog $tight
pglm ex22_2_loglink, noll
glm ly x1 x2, family(gaussian) link(identity) nolog $tight
pglm ex22_2_lognormal, noll

parity_close
