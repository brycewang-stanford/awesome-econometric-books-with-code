* Hardin and Hilbe (2018), Chapter 18 -- clustered data (cluster.do).
* The simulated data sets are drawn in Python (hhsim.py) and read from CSV.
clear all
do hh_setup.do
parity_open ch18

* 18.2-18.4 the ships data: pooled, unconditional and conditional fixed
* effects, random effects
use "$hh/ships", clear
glm accident op_75_79 co_65_69 co_70_74 co_75_79, family(poisson) link(log) vce(cluster ship) exposure(service) nolog $tight
pglm ex18_2_cluster
glm accident op_75_79 co_65_69 co_70_74 co_75_79 i.ship, family(poisson) link(log) exposure(service) nolog $tight
pglm ex18_3_dummies
xtset ship
xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, fe exposure(service) nolog
pex ex18_3_fe
xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, re normal exposure(service) nolog
pall ex18_4_re_normal
psc ex18_4_re_normal_ll e(ll)
xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, re exposure(service) nolog
pall ex18_4_re_gamma
psc ex18_4_re_gamma_ll e(ll)
xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, pa exposure(service) vce(robust) nolog
pex ex18_4_pa

* 18.4 a multinomial outcome with a gamma frailty: the pooled mlogit
import delimited using "$sim/mlogit_frailty.csv", clear asdouble
mlogit y x1 x2, baseoutcome(1) nolog
pall ex18_4_mlogit

* 18.6 measurement error: the true, and the two error-prone, regressors
import delimited using "$sim/meas_error.csv", clear asdouble
glm y x1 x2 x3 x4, nolog $tight
pglm ex18_6_true
glm y x1 x2 a1 b1, nolog $tight
pglm ex18_6_rep1
glm y x1 x2 a2 b2, nolog $tight
pglm ex18_6_rep2

parity_close
