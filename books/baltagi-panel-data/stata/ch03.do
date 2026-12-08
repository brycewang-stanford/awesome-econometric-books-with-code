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
* joint test of firm and year effects (pooled OLS against the dummy model)
quietly regress invest value cap i.firm i.year
quietly testparm i.firm i.year
psc ex3_1_joint_F r(F)
quietly testparm i.firm
psc ex3_1_firm_F r(F)

parity_close
