* Mitchell (2021), Chapter 19 -- complex survey data (NHANES II).
clear all
do ivrm_setup.do
parity_open ch19
use "$iv/nhanes2", clear
svyset psu [pweight=finalwgt], strata(strata)

* 19.2
svy: regress bpsystol c.age##i.female
pex sec19_2_svyreg
margins female, dydx(age)
pmg sec19_2_slopes
margins, at(age=(30 50) female=(0 1))
pmg sec19_2_at
svy, subpop(female): regress bpsystol age
pex sec19_2_subpop

* 19.3
svy: logit highbp c.age##i.female
pex sec19_3_svylogit
margins female, dydx(age)
pmg sec19_3_slopes

parity_close
