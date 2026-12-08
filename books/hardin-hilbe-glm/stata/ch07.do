* Hardin and Hilbe (2018), Chapter 7 -- the inverse Gaussian family (igauss.do).
clear all
do hh_setup.do
parity_open ch07

* 7.5 canonical inverse Gaussian on 25,000 simulated observations
* (drawn in Python: hhsim.py, data set igauss)
import delimited using "$sim/igauss.csv", clear asdouble
glm xig x1 x2, family(igaussian) nolog $tight
pglm ex7_5, noll

* 7.6 noncanonical links: medpar1
use "$hh/medpar1", clear
glm los admitype codes, family(igaussian) link(log) nolog $tight
pglm ex7_6_log, noll
glm los admitype i.codes, family(igaussian) link(log) nolog $tight
pglm ex7_6_log_codes, noll
glm los admitype i.codes, family(igaussian) link(identity) nolog $tight
pglm ex7_6_identity, noll
glm los admitype i.codes, family(igaussian) nolog $tight
pglm ex7_6_canonical, noll

parity_close
