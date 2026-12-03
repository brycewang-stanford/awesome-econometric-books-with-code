* Mitchell (2021), Chapter 19 -- complex survey data (NHANES II).
clear all
do ivrm_setup.do
parity_open ch19
use "$iv/nhanes2", clear
svyset psu [pweight=finalwgt], strata(strata)

* 19.2
svy: regress bpsystol c.age##i.female
pex sec19_2_svyreg
svy, subpop(female): regress bpsystol age
pex sec19_2_subpop

* 19.3
svy: logit highbp c.age##i.female
pex sec19_3_svylogit

parity_close
