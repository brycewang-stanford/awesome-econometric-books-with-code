* Adams, Learning Microeconometrics with R -- Appendix B, R primer (ch13.do).
* The simulated data are the ones ch13_r_primer.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch13

import delimited "$adm/sim/ch13_x.csv", asdouble clear
gen double c = 2 - 3*a + e
mata: a = st_data(., "a"); st_matrix("Q", (rq7(a, .2), rq7(a, .4), rq7(a, .6), rq7(a, .8), rq7(a, 1)))
quietly summarize c
scalar mc = r(mean)
quietly summarize a
pnum sec13_4_summary mean r(mean) sd r(sd) q20 Q[1,1] q40 Q[1,2] q60 Q[1,3] q80 Q[1,4] q100 Q[1,5] mean_c mc
regress c a
pex sec13_4_lm1
* the probit of c > -1500 on a: completely separated with these draws,
* so Stata refuses (r(2000)) and it is not compared
gen double hi = c > -1500
capture noisily probit hi a

parity_close
