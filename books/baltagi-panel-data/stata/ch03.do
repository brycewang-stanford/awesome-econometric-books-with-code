* Baltagi, Chapter 3: the two-way error component model (Grunfeld).
clear all
do bal_setup.do
parity_open ch03

import delimited using "$csv/grunfeld.csv", clear asdouble
xtset firm year

* Table 3.1 (within): firm effects swept out, year effects as dummies
quietly xtreg invest value cap i.year, fe
pex ex3_1_fe
quietly testparm i.year
psc ex3_1_year_F r(F)
* the same fit, two-way within transformation (value and cap only)
pkeep ex3_1_twoway value cap
* Table 3.1 (ML): crossed random effects for firm and year
* (5000 EM iterations before the Newton steps: at its default mixed stops on the flat
* likelihood with a year variance of 14.9352 instead of 14.9410)
quietly mixed invest value cap || _all: R.firm || year:, mle emiterate(5000) emtolerance(1e-15)
pex ex3_1_ml
pnum ex3_1_ml_var firm exp(2*_b[lns1_1_1:_cons]) year exp(2*_b[lns2_1_1:_cons]) resid exp(2*_b[lnsig_e:_cons])
psc ex3_1_ml_ll e(ll)
* joint test of firm and year effects (pooled OLS against the dummy model)
quietly regress invest value cap i.firm i.year
quietly testparm i.firm i.year
psc ex3_1_joint_F r(F)
quietly testparm i.firm
psc ex3_1_firm_F r(F)

parity_close
