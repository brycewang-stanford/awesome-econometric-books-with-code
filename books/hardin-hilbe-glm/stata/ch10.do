* Hardin and Hilbe (2018), Chapter 10 -- the general binomial family (nonlogit.do).
clear all
do hh_setup.do
parity_open ch10

* 10.3 the probit model
use "$hh/heart01", clear
glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) link(probit) nolog $tight
pglm ex10_3_heart
use "$hh/warsaw", clear
glm menarche age, family(binomial total) link(probit) nolog $tight
pglm ex10_3_warsaw, noll

* 10.4 the clog-log and log-log models
use "$hh/heart01", clear
glm death anterior hcabg kk2 kk3 kk4 age2-age4, family(binomial) link(loglog) nolog $tight
pglm ex10_4_loglog
use "$hh/warsaw", clear
glm menarche age, family(binomial total) link(logit) nolog $tight
pglm ex10_4_warsaw_logit, noll
glm menarche age, family(binomial total) link(probit) nolog $tight
pglm ex10_4_warsaw_probit, noll
glm menarche age, family(binomial total) link(loglog) nolog $tight
pglm ex10_4_warsaw_loglog, noll
glm menarche age, family(binomial total) link(cloglog) nolog $tight
pglm ex10_4_warsaw_cloglog, noll

* 10.7 generalized binomial regression: the clog-log GLM of Famoye's paper data
import delimited using "$sim/paper.csv", clear asdouble case(preserve)
glm damage R2 R3 T1 T2 T3 T4 T5 T6 T7 T8 T9 T10, family(binomial examine) link(cloglog) $tight
pglm ex10_7_cloglog, noll

parity_close
